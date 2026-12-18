#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Test suite for SpacePy's PyBats subpackage.

Copyright 2015 University of Michigan
"""

import datetime as dt
import glob
import os
import shutil
import tempfile
import unittest
import warnings

import numpy as np
import numpy.testing

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import spacepy_testing
import spacepy.pybats as pb
import spacepy.pybats.bats as pbs
import spacepy.pybats.ram as ram
import spacepy.pybats.gitm as gitm

__all__ = ['TestParseFileTime', 'TestIdlFile', 'TestRim', 'TestBats2d',
           'TestMagGrid', 'TestSatOrbit', 'TestVirtSat', 'TestImfInput',
           'TestExtraction', 'TestProbeIdlFile', 'TestParsers',
           'TestPlotHelpers', 'TestLogFile']


class TestParseFileTime(unittest.TestCase):
    '''
    Test the parse_filename_time function, which attempts to extract
    the datetime/runtime/run iteration from a standard SWMF file name.
    '''

    from datetime import datetime as dt

    files = ['mag_grid_e20130924-232600.out',
             'y=0_mhd_1_e20130924-220500-054.out',
             'y=0_mhd_2_t00001430_n00031073.out',
             'z=0_mhd_2_t00050000_n00249620.out',
             os.path.join(spacepy_testing.datadir,
                          'pybats_test', 'mag_grid_ascii.out'),
             'y=0_mhd_1_t20140410000000_n00001500.out',
             'z=0_mhd_2_e20140410-000000-000_20140410-000300-000.outs',
             'z=0_mhd_2_n00001500_00001889.outs',
             'log_n000010.log',
             'log_e20140410-000000.log',
             'mag_grid_north_e20130924-232600.out',
             ]
    iters = [None, None, 31073, 249620, None, 1500,
             None, [1500, 1889], 10, None, None]
    times = [None, None, 870, 18000, None, None, None, None, None, None, None]
    dates = [dt(2013, 9, 24, 23, 26, 0), dt(2013, 9, 24, 22, 5, 0),
             None, None, None, dt(2014, 4, 10, 0, 0),
             [dt(2014, 4, 10, 0, 0, 0), dt(2014, 4, 10, 0, 3, 0)], None,
             None, dt(2014, 4, 10, 0, 0, 0), dt(2013, 9, 24, 23, 26, 0)]

    def testParse(self):
        from spacepy.pybats import parse_filename_time
        for f, d, t, i in zip(self.files, self.dates, self.times, self.iters):
            self.assertEqual(parse_filename_time(f), (i, t, d))


class TestQTree(unittest.TestCase):
    '''
    Test building of quad tree for a reasonably complex distribution of points.
    '''
    blocksize = 4
    dx1, dx2, dx3 = 1, 0.5, 0.25

    nleafs, nbranch, npoints = 19, 25, 1024

    def setUp(self):
        '''
        Create grid based on real-world BATS-R-US result representing a
        previous failure case.
        '''

        def make_region(xstart, ystart, nblockx, nblocky, dx):
            '''
            Create a region of points starting at "start".
            '''

            xstart += dx/2
            ystart += dx/2

            x = np.arange(xstart, xstart + nblockx*self.blocksize*dx, dx)
            y = np.arange(ystart, ystart + nblocky*self.blocksize*dx, dx)
            return np.meshgrid(x, y)

        # Build grid by region; convert to 2xNpts array.
        regions = []
        regions.append(make_region(0, 0, 2, 8, self.dx2))
        regions.append(make_region(4, 12, 3, 1, self.dx1))
        regions.append(make_region(4, 8, 2, 1, self.dx1))
        regions.append(make_region(4, 0, 1, 2, self.dx1))
        regions.append(make_region(8, 0, 2, 4, self.dx2))
        regions.append(make_region(12, 8, 2, 2, self.dx2))
        regions.append(make_region(12, 6, 1, 1, self.dx2))
        regions.append(make_region(14, 6, 2, 2, self.dx3))
        regions.append(make_region(12, 0, 4, 6, self.dx3))

        xall, yall = np.zeros(0), np.zeros(0)
        for x, y in regions:
            xall = np.append(xall, x.flatten())
            yall = np.append(yall, y.flatten())

        self.points = np.array([xall, yall])

    def testBuildTree(self):
        from spacepy.pybats import qotree
        tree = qotree.QTree(self.points, blocksize=4)

        self.assertEqual(tree.blocksize, self.blocksize)
        self.assertEqual(tree.nleafs, self.nleafs)
        self.assertEqual(tree.nbranch, self.nbranch)
        self.assertEqual(tree.npoints, self.npoints)
        self.assertEqual(tree.dx_min, self.dx3)
        self.assertEqual(tree.dx_max, self.dx1)


class TestCalcNdens(unittest.TestCase):
    '''Test the pybats.bats _calc_ndens function'''
    # Recognized species:
    mass = {'hp': 1.0, 'op': 16.0, 'he': 4.0,
            'sw': 1.0, 'o': 16.0, 'h': 1.0, 'iono': 1.0, '': 1.0}

    case1 = {'rho': np.array([42.]), 'oprho': np.array([32.]),
             'hprho': np.array([2.]), 'herho': np.array([8.])}

    def testCalcNdens(self):
        pbs._calc_ndens(self.case1)
        self.assertEqual(self.case1['N'][0], 6.)
        for s in ('hp', 'op', 'he'):
            self.assertEqual(self.case1[s+'N'][0], 2.0)
            self.assertEqual(self.case1[s+'Frac'][0], 100.0/3.0)


class TestParsers(unittest.TestCase):
    '''
    Test different text-parsing helper classes.
    '''

    # For variable names to latex conversion (from a 3 fluid run.)
    knownTex = {'grid': 'grid', 'x': 'x', 'y': 'y',
                'rho': '$\rho_{}$', 'ux': '$U_{x}$', 'uy': '$U_{y}$',
                'uz': '$U_{z}$', 'bx': '$B_{x}$', 'by': '$B_{y}$',
                'bz': '$B_{z}$', 'pe': 'pe', 'p': '$P_{}$',
                'swrho': '$\rho_{sw}$', 'swux': '$U_{x, sw}$',
                'swuy': '$U_{y, sw}$', 'swuz': '$U_{z, sw}$',
                'swp': '$P_{sw}$', 'hprho': '$\rho_{hp}$',
                'hpux': '$U_{x, hp}$', 'hpuy': '$U_{y, hp}$',
                'hpuz': '$U_{z, hp}$', 'hpp': '$P_{hp}$',
                'oprho': '$\rho_{op}$', 'opux': '$U_{x, op}$',
                'opuy': '$U_{y, op}$', 'opuz': '$U_{z, op}$',
                'opp': '$P_{op}$', 'jx': '$J_{x}$', 'jy': '$J_{y}$',
                'jz': '$J_{z}$'}

    # For parsing TecPlot variable names:
    tecText = 'VARIABLES ="X [R]", "Y [R]", "Z [R]", "Rho [amu/cm^3]", ' + \
        '"U_x [km/s]", "U_y [km/s]", "U_z [km/s]", "B_x [nT]", ' + \
        '"B_y [nT]", "B_z [nT]", "P [nPa]", "J_x [`mA/m^2]", ' + \
        '"J_y [`mA/m^2]", "J_z [`mA/m^2]"'

    knownTec = [('x', 'R'), ('y', 'R'), ('z', 'R'), ('rho', 'amu/cm^3'),
                ('u_x', 'km/s'), ('u_y', 'km/s'), ('u_z', 'km/s'),
                ('b_x', 'nT'), ('b_y', 'nT'), ('b_z', 'nT'), ('p', 'nPa'),
                ('j_x', '`mA/m^2'), ('j_y', '`mA/m^2'), ('j_z', '`mA/m^2')]

    def testTexParse(self):
        for varname in self.knownTex:
            self.assertEqual(self.knownTex[varname].encode('unicode-escape'),
                             pb.mhdname_to_tex(varname).encode())

    def testTecParse(self):
        self.assertEqual(self.knownTec, pb.parse_tecvars(self.tecText))


class TestPlotHelpers(unittest.TestCase):
    '''
    Test functions that assist in creating more complicated plots.
    '''
    ax = plt.axes()

    def testAddPlanet(self):
        from matplotlib.patches import Circle, Wedge

        body, arch = pb.add_planet(self.ax)
        self.assertEqual(type(body), Circle)
        self.assertEqual(type(arch), Wedge)
        body, arch = pb.add_planet(self.ax, rad=10, ang=45.0)
        self.assertEqual(type(body), Circle)
        self.assertEqual(type(arch), Wedge)
        body, arch = pb.add_planet(self.ax, add_night=False)
        self.assertEqual(type(body), Circle)
        self.assertEqual(type(arch), Wedge)

    def testAddBody(self):
        pb.add_body(self.ax)
        pb.add_body(self.ax, show_planet=False)

    def tearDown(self):
        import matplotlib.pyplot as plt
        plt.close('all')


class TestProbeIdlFile(unittest.TestCase):
    '''
    Test the function :func:`spacepy.pybats._probe_idlfile` across many
    different compatible files.
    '''

    filelist = [os.path.join(spacepy_testing.datadir, 'pybats_test',
                             'y=0_mhd_1_e20140410-000050.out'),
                os.path.join(spacepy_testing.datadir, 'pybats_test',
                             'y0_ascii.out'),
                os.path.join(spacepy_testing.datadir, 'pybats_test',
                             'mag_grid_binary.out'),
                os.path.join(spacepy_testing.datadir, 'pybats_test',
                             'mag_grid_ascii.out')]

    knownResponses = [('bin', '<', np.dtype('int32'), np.dtype('float32')),
                      ('asc', False, False, False),
                      ('bin', '<', np.dtype('int32'), np.dtype('float64')),
                      ('asc', False, False, False)]

    def testProbe(self):
        # Loop over various IdlFile files:
        for f, known in zip(self.filelist, self.knownResponses):
            # Probe to get format, binary information:
            response = pb._probe_idlfile(f)
            # Test for correct responses:
            for r, k in zip(response, known):
                self.assertEqual(r, k)


class TestScanBinHeader(unittest.TestCase):
    '''
    Test to ensure _scan_bin_header is properly working.
    '''

    # Files that have a single frame:
    files_single = [os.path.join(spacepy_testing.datadir, 'pybats_test',
                                 'y=0_mhd_1_e20140410-000050.out'),
                    os.path.join(spacepy_testing.datadir, 'pybats_test',
                                 'mag_grid_binary.out')]
    # File that has multiple frames:
    file_multi = os.path.join(spacepy_testing.datadir, 'pybats_test',
                              'y=0_mhd_1_e20140410-000000-000_20140410-000200-000.outs')

    # Responses from single-frame files:
    knownSingle = [{'iter': 68, 'runtime': 10., 'ndim': 2,
                    'nvar': 15, 'end': 175288},
                   {'iter': 0, 'runtime': 10., 'ndim': 2,
                    'nvar': 15, 'end': 2416}]

    # Responses from multi-frame file:
    knownMulti = [{'start': 0, 'iter': 2500, 'runtime': 0.0, 'ndim': 2,
                   'nvar': 11, 'end': 4512},
                  {'start': 4512, 'iter': 2512, 'runtime': 120.0, 'ndim': 2,
                   'nvar': 11, 'end': 9024}]

    def testOneFrame(self):
        '''Test files that only have one epoch frame.'''

        # Open files, get file properties, then probe header and test
        # against known values:
        for f, known in zip(self.files_single, self.knownSingle):
            props = pb._probe_idlfile(f)
            with open(f, 'rb') as data:
                info = pb._scan_bin_header(data, *props[1:])
                for key in known:
                    self.assertEqual(info[key], known[key])

    def testMultiFrame(self):
        '''Test files that have more than one epoch frame.'''

        # Test the only two frames in the file.
        # The ability to scan the number of entries in a file is
        # located within the IdlBin class.
        props = pb._probe_idlfile(self.file_multi)
        with open(self.file_multi, 'rb') as data:
            for known in self.knownMulti:
                info = pb._scan_bin_header(data, *props[1:])
                for key in known:
                    self.assertEqual(info[key], known[key])


class TestScanAsciiHeader(unittest.TestCase):
    '''
    Test scanning of headers within ASCII-formatted IDL files.
    '''

    # Files that have a single frame:
    files_single = [os.path.join(spacepy_testing.datadir, 'pybats_test',
                                 'y0_ascii.out'),
                    os.path.join(spacepy_testing.datadir, 'pybats_test',
                                 'units_in_fifth_row.out'),
                    os.path.join(spacepy_testing.datadir, 'pybats_test',
                                 'mag_grid_ascii.out')]

    # File that has multiple frames:
    file_multi = os.path.join(spacepy_testing.datadir, 'pybats_test',
                              'mag_grid_ascii.outs')

    # Responses from single-frame files:
    knownSingle = [{'iter': 68, 'runtime': 10., 'ndim': -2,
                    'nvar': 15, 'end': 786163, 'nparam': 3},
                   {'iter': 5, 'runtime': 4.32e4, 'ndim': 2,
                    'nvar': 3, 'end': 1909},
                   {'iter': 0, 'runtime': 10., 'ndim': 2,
                    'nvar': 15, 'end': 2975, 'nparam': 0}]

    knownMulti = [{'start': 0, 'iter': 0, 'runtime': 10.0, 'ndim': 2,
                   'nvar': 15, 'end': 2975, 'nparam': 0},
                  {'start': 2975, 'iter': 10, 'runtime': 20.0, 'ndim': 2,
                   'nvar': 15, 'end': 5951, 'nparam': 0},
                  {'start': 5951, 'iter': 20, 'runtime': 30.0, 'ndim': 2,
                   'nvar': 15, 'end': 8927, 'nparam': 0}]

    def setUp(self):
        '''
        Build multi-entry ascii .outs file from existing single-entry file.
        '''

        with open(self.files_single[-1], 'rb') as f:
            lines = f.readlines()

        with open(self.file_multi, 'wb') as f:
            # First entry:
            f.writelines(lines)
            # Second entry:
            f.write(lines[0])
            f.write(b'      10  2.0000000000E+01  2  0 15\n')
            f.writelines(lines[2:])
            # Third entry:
            f.write(lines[0])
            f.write(b'      20  3.0000000000E+01  2  0 15\n')
            f.writelines(lines[2:])

    def tearDown(self):
        '''Remove extra files'''

        os.remove(self.file_multi)

    def testOneFrame(self):
        '''Test files that only have one epoch frame.'''

        # Open files, get file properties, then probe header and test
        # against known values:
        for f, known in zip(self.files_single, self.knownSingle):
            props = pb._probe_idlfile(f)
            with open(f, 'rb') as data:
                info = pb._scan_ascii_header(data, *props[1:])
                for key in known:
                    self.assertEqual(info[key], known[key])

    def testMultiFrame(self):
        '''Test files that have more than one epoch frame.'''

        # Test the only two frames in the file.
        # The ability to scan the number of entries in a file is
        # located within the IdlBin class.
        props = pb._probe_idlfile(self.file_multi)
        with open(self.file_multi, 'rb') as data:
            for known in self.knownMulti:
                info = pb._scan_ascii_header(data, *props[1:])
                for key in known:
                    with self.subTest(key=key):
                        self.assertEqual(info[key], known[key])


class TestIdlFile(unittest.TestCase):
    '''
    Test the class :class:`spacepy.pybats.IdlFile` for different output
    file types and formats (ascii and binary).
    '''

    # Name for our temporary ASCII .outs file:
    asciiouts = os.path.join(spacepy_testing.datadir, 'pybats_test',
                             'y0_ascii_e20140410-000010-000_20140410-000200-000.outs')

    # Known values for single-frame *.out files:
    varnames = 'x z rho ux uy uz bx by bz p b1x b1y b1z e jx jy jz'
    units = 'R R Mp/cc km/s km/s km/s nT nT nT nPa nT nT nT J/m3 uA/m2 uA/m2 uA/m2'
    knownMhdUnits = dict(zip(varnames.split(), units.split()))
    knownMhdXmax = 31.0
    knownMhdXmin = -220.0
    knownMhdZlim = 124.0
    knownMhdTime = dt.datetime(2014, 4, 10, 0, 0, 50)
    # first 8 X positions in the y0_ascii.out file:
    knownMhdX_unsorted = [-220., -212., -204., -196.,
                          -188., -180., -172., -164.]

    # Known values for multi-frame *.outs files:
    # Time/iteration range covered by files:
    knownIterRng1 = [2500, 2512]
    knownIterRng2 = [2500, 2512]
    knownIterRng3 = [0, 10, 20]
    knownRtimeRng1 = [0.0, 120.0]
    knownRtimeRng2 = [0.0, 120.0]
    knownRtimeRng3 = [10., 60., 120.]
    knownTimeRng1 = [dt.datetime(2014, 4, 10, 0, 0),
                     dt.datetime(2014, 4, 10, 0, 2)]
    knownTimeRng2 = [dt.datetime(2014, 4, 10, 0, 0),
                     dt.datetime(2014, 4, 10, 0, 2)]
    knownTimeRng3 = [dt.datetime(2014, 4, 10, 0, 0, 10),
                     dt.datetime(2014, 4, 10, 0, 2)]

    knownMax1 = {"Rho": 14.871581077575684, "Ux": -1093.626953125,
                 "Bz": 4.795100212097168, "P": 2.5764927864074707,
                 "jy": 0.0006453984533436596}
    knownMax2 = {"Rho": 14.71767520904541, "Ux": -1107.3873291015625,
                 "Bz": 4.878035068511963, "P": 2.2604243755340576,
                 "jy": 0.0007115363841876388}
    knownMax3 = {"Rho": 28.0, "Ux": 7.8484486461,
                 "Bz": 655.48081199, "P": 0.16305741424,
                 "jy": 0.001981114211}

    knownFluxUnits = ['eV', 'km', 'cm-3eV-1s-1', 'cm-3eV-1s-1', 'cm-3eV-1s-1']

    def setUp(self):
        '''Build multi-frame ASCII .outs file'''

        filename = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                'y0_ascii.out')

        with open(filename, 'r') as f:
            lines = f.readlines()

        with open(self.asciiouts, 'w') as f:
            # First entry:
            f.writelines(lines)
            # Second entry:
            f.write(lines[0])
            f.write('      10  6.0000000000E+01 -2  3 15\n')
            f.writelines(lines[2:])
            # Third entry:
            f.write(lines[0])
            f.write('      20  1.2000000000E+02 -2  3 15\n')
            f.writelines(lines[2:])

    def tearDown(self):
        '''Remove temporary files.'''
        os.remove(self.asciiouts)

    def testBinary(self):
        # Open file:
        mhd = pb.IdlFile(os.path.join(spacepy_testing.datadir,
                                      'pybats_test',
                                      'y=0_mhd_1_e20140410-000050.out'))

        # Test time attribute:
        self.assertEqual(self.knownMhdTime, mhd.attrs['time'])

        # Test units are loaded correctly:
        for v in mhd:
            if v not in self.varnames:
                continue
            self.assertEqual(self.knownMhdUnits[v], mhd[v].attrs['units'])

        # Test values inside of mhd:
        self.assertEqual(self.knownMhdXmax, mhd['x'].max())
        self.assertEqual(self.knownMhdXmin, mhd['x'].min())
        self.assertEqual(self.knownMhdZlim, mhd['z'].max())
        self.assertEqual(self.knownMhdZlim*-1, mhd['z'].min())
        for v in range(len(self.knownMhdX_unsorted)):
            self.assertEqual(self.knownMhdX_unsorted[v], (mhd['x'])[v])

    def testAscii(self):
        # Open file:
        mhd = pb.IdlFile(os.path.join(
            spacepy_testing.datadir, 'pybats_test', 'y0_ascii.out'))

        # Test units are loaded correctly:
        for v in mhd:
            if v not in self.varnames:
                continue
            self.assertEqual(self.knownMhdUnits[v], mhd[v].attrs['units'])

        # Test values inside of mhd:
        self.assertEqual(self.knownMhdXmax, mhd['x'].max())
        self.assertEqual(self.knownMhdXmin, mhd['x'].min())
        self.assertEqual(self.knownMhdZlim, mhd['z'].max())
        self.assertEqual(self.knownMhdZlim*-1, mhd['z'].min())
        self.assertIsNone(mhd.attrs['time'])
        for v in range(len(self.knownMhdX_unsorted)):
            self.assertEqual(self.knownMhdX_unsorted[v], (mhd['x'])[v])


        # Test file with different units in different part of header.
        #  header=None option needed to avoid unit parsing errors.
        flux = pb.IdlFile(os.path.join(
            spacepy_testing.datadir, 'pybats_test', 'units_in_fifth_row.out'), header=None)
        for v in flux:
            if v not in self.varnames:
                continue
            self.assertEqual(self.knownFluxUnits[v], flux[v].attrs['units'])
        self.assertIsNone(flux.attrs['time'])
        self.assertEqual(0, np.sum(flux['Omni[cm-3eV-1s-1]'] != 0)) # all zero

        # test warning if you try to interpret units from a non-standard header
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")

            with self.assertRaises(KeyError):
                 flux = pb.IdlFile(os.path.join(
                            spacepy_testing.datadir, 'pybats_test', 'units_in_fifth_row.out'))

            # After the exception is caught, verify the warning
            self.assertEqual(len(w), 2)
            self.assertTrue(issubclass(w[0].category, UserWarning))
            self.assertIn('First line interpreted as units, ' +'but does not match the number of vars + dims',
                          str(w[0].message))

    def testReadOuts(self):
        # Start with y=0 slice MHD outs file:
        mhd = pb.IdlFile(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                      'y=0_mhd_1_e20140410-000000-000_20140410-000200-000.outs'))

        for i in range(len(self.knownIterRng1)):
            self.assertEqual(self.knownIterRng1[i], mhd.attrs['iter_range'][i])
            self.assertEqual(self.knownRtimeRng1[i], mhd.attrs['runtime_range'][i])
            self.assertEqual(self.knownTimeRng1[i], mhd.attrs['time_range'][i])

    def testSwitchFrameBin(self):
        '''
        Test our ability to open on arbitrary frame and change frame - Binary
        '''

        # Start with y=0 slice MHD outs file, but start on 2nd frame:
        f = os.path.join(spacepy_testing.datadir, 'pybats_test',
                         'y=0_mhd_1_e20140410-000000-000_20140410-000200-000.outs')
        mhd = pb.IdlFile(f, iframe=1)

        # Check against 2nd frame info:
        self.assertEqual(self.knownIterRng2[1], mhd.attrs['iter'])
        self.assertEqual(self.knownRtimeRng2[1], mhd.attrs['runtime'])
        self.assertEqual(self.knownTimeRng2[1], mhd.attrs['time'])

        # Check against 2nd frame data:
        for v in ['Rho', 'Ux', 'Bz', 'P', 'jy']:
            self.assertAlmostEqual(self.knownMax2[v], mhd[v].max(), places=14)

        # Switch frames, check for successful update of attributes:
        mhd.switch_frame(0)
        self.assertEqual(self.knownIterRng1[0], mhd.attrs['iter'])
        self.assertEqual(self.knownRtimeRng1[0], mhd.attrs['runtime'])
        self.assertEqual(self.knownTimeRng1[0], mhd.attrs['time'])

        # Check against 1st frame data:
        for v in ['Rho', 'Ux', 'Bz', 'P', 'jy']:
            self.assertAlmostEqual(self.knownMax1[v], mhd[v].max(), places=14)

    def testSwitchFrameAscii(self):
        '''
        Test our ability to open on arbitrary frame and change frame - ASCII
        '''

        # Start with y=0 slice MHD outs file, but start on 2nd frame:
        mhd = pb.IdlFile(self.asciiouts, iframe=2)

        # Check against 2nd frame info:
        self.assertEqual(self.knownIterRng3[2], mhd.attrs['iter'])
        self.assertEqual(self.knownRtimeRng3[2], mhd.attrs['runtime'])
        self.assertEqual(self.knownTimeRng3[1], mhd.attrs['time'])

        # Check against 2nd frame data:
        for v in ['Rho', 'Ux', 'Bz', 'P', 'jy']:
            self.assertAlmostEqual(self.knownMax3[v], mhd[v.lower()].max(),
                                   places=9)

        # Switch frames, check for successful update of attributes:
        mhd.switch_frame(0)
        self.assertEqual(self.knownTimeRng3[0], mhd.attrs['time'])
        mhd.switch_frame(1)
        self.assertEqual(self.knownIterRng3[1], mhd.attrs['iter'])

        # Check against 1st frame data:
        for v in ['Rho', 'Ux', 'Bz', 'P', 'jy']:
            self.assertAlmostEqual(self.knownMax3[v], mhd[v.lower()].max(),
                                   places=9)


class TestLogFile(unittest.TestCase):
    import datetime as dt
    from spacepy.pybats import LogFile

    names = 'iter dt rho mx my mz p bx by bz pmin pmax dst_sm dstflx_R=3.0'.split()
    vals1 = [522, 1.07725E-001, 1.22266E+001, -2.61835E-014, -5.97144E-016,
             8.74433E-016, 5.98567E-001, 3.33039E+000, -1.42289E+000,
             -4.82856E+000, 1.56202E-001, 2.06341E+001, -9.88068E-001,
             -1.43109E+001]
    vals2 = [172,  1.93450E-001, 1.22249E+001, -2.61702E-014, -5.96591E-016,
             8.73380E-016,  6.00406E-001,  3.32447E+000, -1.40840E+000,
             -4.83217E+000,  1.46799E-001,  2.05759E+001, -1.42995E+000,
             -1.44595E+001]
    knownEntry1 = dict(zip(names, vals1))
    knownEntry2 = dict(zip(names, vals2))
    knownTime1 = dt.datetime(2014, 4, 10, 0, 2, 0, 0)
    knownTime2 = dt.datetime(2000, 1, 1, 0, 2, 52, 0)

    def setUp(self):
        self.pth = os.path.dirname(os.path.abspath(__file__))

    def testReadTime(self):
        '''Read a file that has date/time information.'''
        log = self.LogFile(os.path.join(self.pth, 'data', 'pybats_test',
                                        'log_e20140410-000000.log'))
        for n in self.knownEntry1:
            self.assertEqual(self.knownEntry1[n], log[n][-1])
        self.assertEqual(self.knownTime1, log['time'][-1])

    def testReadNoTime(self):
        '''Read a file that does not have time information.'''
        log = self.LogFile(os.path.join(self.pth, 'data', 'pybats_test',
                                        'log_n000010.log'))
        for n in self.knownEntry2:
            self.assertEqual(self.knownEntry2[n], log[n][-1])
        self.assertEqual(self.knownTime2, log['time'][-1])


class TestBatsLog(unittest.TestCase):
    '''Test BatsLog features that haven't already been tested in parent class'''

    def setUp(self):
        self.pth = os.path.dirname(os.path.abspath(__file__))

    def testPlot(self):
        '''Test all plotting features associated with BatsLog class'''
        # Open our data.
        log = pbs.BatsLog(os.path.join(self.pth, 'data', 'pybats_test',
                                       'log_e20140410-000000.log'))

        # Fake some observed data:
        time = np.array([log['time'][0], log['time'][-1]])
        log.obs_dst = {'time': time, 'dst': [-1, 1]}
        log.obs_sym = {'time': time, 'sym-h': [1, -1]}

        # Create plot with default style:
        fig, ax = log.add_dst_quicklook(plot_obs=True, plot_sym=True,
                                        epoch=log['time'][5])
        self.assertTrue(isinstance(fig, plt.Figure))
        self.assertTrue(isinstance(ax,  plt.Axes))

        # Create plot with custom style:
        fig, ax = log.add_dst_quicklook(plot_obs=True, plot_sym=True,
                                        epoch=log['time'][5], dstvar='dst_sm',
                                        obs_kwargs={'ls': '--', 'c': 'k'},
                                        sym_kwargs={'ls': ':', 'c': 'orange'},
                                        lw=5)
        self.assertTrue(isinstance(fig, plt.Figure))
        self.assertTrue(isinstance(ax,  plt.Axes))

        # Test plotting with non-existant variable:
        fig, ax = log.add_dst_quicklook(dstvar='invalid')
        self.assertIs(fig, None)
        self.assertIs(ax,  None)


class TestRim(unittest.TestCase):

    # Solutions for calc_I:
    knownI = {'n_I': 2.4567986751877576e-10,
              'n_Iup': 0.25176036603984825,
              'n_Idown': -0.25176036579416844,
              's_I': -8.211648588249157e-10,
              's_Iup': 0.2517603660687805,
              's_Idown': -0.2517603668899454}

    def testReadZip(self):
        from spacepy.pybats import rim

        # Open file:
        iono = rim.Iono(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                     'it000321_104510_000.idl.gz'))

    def testReadAscii(self):
        import gzip
        from os import remove
        from shutil import copyfileobj
        from spacepy.pybats import rim

        try:
            # Unzip file and create a copy of it:
            name_in = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                   'it000321_104510_000.idl.gz')
            name_out = name_in[:-3]
            with gzip.open(name_in, 'rb') as f_in, open(name_out, 'wb') as f_out:
                copyfileobj(f_in, f_out)

            # Test file:
            iono = rim.Iono(name_out)
        finally:
            # Remove temp file:
            remove(name_out)

    def testReadWrapped(self):
        '''Test reading files where entries are wrapped over multiple lines.'''
        from spacepy.pybats import rim
        iono = rim.Iono(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                     'it_wrapped.idl.gz'))

    def testIonoCalc(self):
        '''Test calculations made by rim.Iono objects.'''
        from spacepy.pybats import rim

        iono = rim.Iono(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                     'it000321_104510_000.idl.gz'))
        iono.calc_I()
        for key in self.knownI:
            self.assertAlmostEqual(self.knownI[key], iono[key])

    def testAddCont(self):
        from spacepy.pybats import rim
        import matplotlib.pyplot as plt

        iono = rim.Iono(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                     'it000321_104510_000.idl.gz'))
        out = iono.add_cont('n_jr', add_cbar=True)

        self.assertTrue(isinstance(out[0], plt.Figure))
        self.assertTrue(isinstance(out[1], plt.Axes))
        self.assertTrue(isinstance(out[2], matplotlib.contour.QuadContourSet))
        self.assertTrue(isinstance(out[3], matplotlib.colorbar.Colorbar))

        out = iono.add_cont('n_jr', cmap='l_bwr')

        self.assertTrue(isinstance(out[0], plt.Figure))
        self.assertTrue(isinstance(out[1], plt.Axes))
        self.assertTrue(isinstance(out[2], matplotlib.contour.QuadContourSet))
        self.assertFalse(out[3])  # No color bar.


class TestBats2d(spacepy_testing.TestPlot):
    '''
    Test functionality of Bats2d objects.
    '''
    knownMax1 = {'jx': 1.4496836229227483e-05, 'jbz': 7.309692051649108e-08,
                 'wy': 0.0, 'u': 1285.6114501953125}
    knownMax2 = {'jx': 1.680669083725661e-05, 'jbz': 8.276679608343329e-08,
                 'wy': 0.0, 'u': 1285.6114501953125}
    knownCalcSingle = [8.6176513671875, 9.724967e-11, 1.0006003, 400.0,
                       0.0067278803, 0.009994, 0.99992746, 399.99097,
                       -2.691152, 0.4002311, 8.664787, 9.730319e-17, 9.760558]
    calcnames = ['t', 'j', 'b', 'u', 'bx_hat', 'by_hat', 'bz_hat',
                 'u_perp', 'u_par', 'E', 'beta', 'jb', 'alfven']

    def setUp(self):
        super().setUp()
        self.mhd = pbs.Bats2d(os.path.join(spacepy_testing.datadir,
                                           'pybats_test', 'y0_ascii.out'))
        self.outs = pbs.Bats2d(os.path.join(spacepy_testing.datadir,
                                            'pybats_test',
                                            'y=0_mhd_1_e20140410-000000-000_' +
                                            '20140410-000200-000.outs'))

    def testCalcSingle(self):
        # Test all calculations:
        self.mhd.calc_all()

        for v, x in zip(self.calcnames, self.knownCalcSingle):
            self.assertAlmostEqual(x, self.mhd[v][0], places=4)

    def testSwitchFrame(self):
        '''Test switching frames and associated calculations'''
        # Perform some calculations on the first data frame:
        self.outs.calc_utotal()
        self.outs.calc_jxb()
        self.outs.calc_vort(conv=0)  # Test maintaing kwargs between frames

        # Check initial calculated max values against reference:
        for k in self.knownMax1:
            self.assertAlmostEqual(self.outs[k].max(), self.knownMax1[k])

        # Switch frames and ensure that values update:
        self.outs.switch_frame(1)
        for k in self.knownMax2:
            self.assertAlmostEqual(self.outs[k].max(), self.knownMax2[k])

    def testMultispecies(self):
        # Open file:
        mhd = pbs.Bats2d(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                      'cut_multispecies.out'))
        mspec_varnames = 'x Rho Ux Uy Uz Bx By Bz P OpRho OpUx OpUy OpUz OpP jx jy jz g rbody cuty cutz'.split()
        mspec_units = 'km Mp/cc km/s km/s km/s nT nT nT nPa Mp/cc km/s km/s km/s nPa uA/m2 uA/m2 uA/m2'.split()
        knownMultispecUnits = dict(zip(mspec_varnames,
                                       mspec_units))

        # Test units are loaded correctly:
        for v in mhd:
            if v not in mspec_varnames:
                continue
            self.assertEqual(knownMultispecUnits[v], mhd[v].attrs['units'])

        mhd.calc_all(exclude=['calc_gradP', 'calc_vort'])

    def testPlotting(self):
        '''
        Create a contour plot, add stream traces with arrows,
        close plot, pass if no Exceptions.  This is a basic test that
        ensures that all methods and functions underlying contours and
        field line tracing are at least operating to completion.
        '''
        # Test adding a basic contour:
        fig, ax, cnt, cbar = self.mhd.add_contour('x', 'z', 'p', add_cbar=True)

        # Test adding field lines via "add_b_magsphere":
        self.mhd.add_b_magsphere(target=ax, narrow=5)

        # Test adding streams via "add_stream_scatter":
        self.mhd.add_stream_scatter('ux', 'uz', target=ax, narrow=1)

        # Ensure the correct object is returned.
        self.assertTrue(isinstance(fig, plt.Figure))

    def testAddStreamScatter(self):
        '''Test add_stream_scatter for axes ranges, other edge cases.'''
        # Test adding a basic contour:
        out = self.mhd.add_contour('x', 'z', 'p', xlim=[-10, 10],
                                   ylim=[-10, 10])

        # Test adding streams via "add_stream_scatter":
        self.mhd.add_stream_scatter('ux', 'uz', target=out[1], narrow=1)

        # Ensure axes ranges did not change:
        for axrange in (out[1].get_xlim(), out[1].get_ylim()):
            self.assertEqual((-10, 10), axrange)

        # Ensure the correct object is returned.
        self.assertTrue(isinstance(out[0], plt.Figure))

    def testGetStreamBad(self):
        """Get a streamline with a start point outside the input grid"""
        with self.assertRaises(ValueError) as cm:
            # X range is -220 to 31 (Z==0 is in range)
            self.mhd.get_stream(50, 0, 'ux', 'uz', method='rk4')
        self.assertEqual(
            'Start value 50 out of range for variable x.',
            str(cm.exception))
        with self.assertRaises(ValueError) as cm:
            # Z range is -124 to 124 (X==0 is in range)
            self.mhd.get_stream(0, 150, 'ux', 'uz', method='rk4')
        self.assertEqual(
            'Start value 150 out of range for variable z.',
            str(cm.exception))

    def testPlotOuts(self):
        '''
        Create plot from binary outs

        Make grid resolution and contour plot
        '''
        fig, ax = self.outs.add_grid_plot()
        fig, ax, cont, cbar = self.outs.add_contour(
            'x', 'z', 'p', 21, dolog=True, target=ax, filled=False)
        self.assertTrue(isinstance(fig, plt.Figure))
        children = ax.get_children()
        import matplotlib.patches
        polys = [c for c in children
                 if isinstance(c, matplotlib.patches.Polygon)]
        self.assertEqual(1, len(polys))
        p = polys[0]
        numpy.testing.assert_array_equal(
            p.get_xy(),
            [[-32, -32], [32, -32], [32, 32], [-32, 32], [-32, -32]]
            )


class TestMagGrid(unittest.TestCase):
    '''
    Test the class :class:`spacepy.pybats.bats.MagGridFile` to ensure opening,
    handling, and calculations are working correctly.
    '''

    knownDbnMax = 8.0770346781
    knownDbhMax = 8.07703468843
    knownPedMax = 2.783385368

    def testOpen(self):
        # Open both binary and ascii versions of same data.
        # Ensure expected values are loaded.

        m1 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test', 'mag_grid_ascii.out'))
        m2 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test',
                                          'mag_grid_binary.out'))

        self.assertAlmostEqual(self.knownDbnMax, m1['dBn'].max())
        self.assertAlmostEqual(self.knownPedMax, m1['dBnPed'].max())
        self.assertAlmostEqual(self.knownDbnMax, m2['dBn'].max())
        self.assertAlmostEqual(self.knownPedMax, m2['dBnPed'].max())

    def testOpenTypeGuess(self):
        # Open both binary and ascii versions of same data
        # without specifying the type.
        # Ensure expected values are loaded.
        m1 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test', 'mag_grid_ascii.out'))
        m2 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test',
                                          'mag_grid_binary.out'))

        self.assertAlmostEqual(self.knownDbnMax, m1['dBn'].max())
        self.assertAlmostEqual(self.knownPedMax, m1['dBnPed'].max())
        self.assertAlmostEqual(self.knownDbnMax, m2['dBn'].max())
        self.assertAlmostEqual(self.knownPedMax, m2['dBnPed'].max())

    def testCalc(self):
        # Open both binary and ascii versions of same data.
        # Ensure calculations give expected values.
        m1 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test', 'mag_grid_ascii.out'))
        m2 = pbs.MagGridFile(os.path.join(spacepy_testing.datadir,
                                          'pybats_test',
                                          'mag_grid_binary.out'))

        # Calculation of H-component:
        m1.calc_h()
        m2.calc_h()
        self.assertAlmostEqual(self.knownDbhMax, m1['dBh'].max())
        self.assertAlmostEqual(self.knownDbhMax, m2['dBh'].max())


class TestSatOrbit(unittest.TestCase):
    '''
    Test reading and writing of satellite orbit files.
    '''
    def setUp(self):
        # Create 5 minutes of fake data:
        self.start = dt.datetime(2000, 1, 1)
        self.time = np.array([self.start+dt.timedelta(minutes=i)
                              for i in range(5)])

        self.pos = np.zeros((3, 5))
        for i in range(5):
            self.pos[:, i] = [i, 10.+i, 100.+i]

    def testWrite(self):
        '''
        Create a file from scratch.
        '''
        from os import remove
        from spacepy.pybats import SatOrbit
        from numpy.testing import assert_array_equal as assert_array
        try:
            # New empty object:
            sat = SatOrbit()

            # Load in fake data:
            sat['time'] = self.time
            sat['xyz'] = self.pos

            # Add some info:
            sat.attrs['coor'] = 'SMG'
            sat.attrs['file'] = 'tempsat.dat'
            sat.attrs['head'] = ['test', 'header', 'values']

            sat.write()
            os.listdir('.')

            # Now, test the integrity of the file:
            sat = SatOrbit('./tempsat.dat')

            # Check header:
            self.assertEqual(sorted(sat.attrs['head']),
                             sorted(['test', 'header', 'values']))
            self.assertEqual(sat.attrs['coor'], 'SMG')

            # Check time and position:
            assert_array(sat['time'], self.time)
            assert_array(sat['xyz'], self.pos)
        finally:
            # Get rid of file:
            remove('./tempsat.dat')

    def testRead(self):
        from spacepy.pybats import SatOrbit
        from numpy.testing import assert_array_equal as assert_array

        sat = SatOrbit(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                    'testsat.dat'))

        # Check header:
        self.assertEqual(sorted(sat.attrs['head']),
                         sorted(['test', 'header', 'values']))
        self.assertEqual(sat.attrs['coor'], 'SMG')

        # Check time and position:
        assert_array(sat['time'], self.time)
        assert_array(sat['xyz'], self.pos)


class TestVirtSat(unittest.TestCase):
    '''
    Test the class :class:`spacepy.pybats.VirtSat` to ensure opening, handling,
    and calculations are working correctly.
    '''

    knownSatXmax = -1.6397
    knownSatPmax = 0.00509526
    knownSatOmax = 1.72270E-04
    knownSatHmax = 1.72235

    def testOpen(self):
        # Open file, ensure values are read properly.
        sat = pbs.VirtSat(os.path.join(spacepy_testing.datadir,
                                       'pybats_test', 'sat_multispecies.sat'))
        self.assertEqual(self.knownSatXmax, sat['x'].max())
        self.assertEqual(self.knownSatPmax, sat['p'].max())
        self.assertEqual(self.knownSatHmax, sat['rhoh'].max())
        self.assertEqual(self.knownSatOmax, sat['rhoo'].max())

    def testCalc(self):
        # Test various unit calculations
        sat = pbs.VirtSat(os.path.join(spacepy_testing.datadir,
                                       'pybats_test', 'sat_multispecies.sat'))

        # Test calculation of species number density:
        sat.calc_ndens()
        self.assertTrue('N' in sat)
        self.assertEqual(100, sat['oFrac'][0]+sat['hFrac'][0]+sat['heFrac'][0])


class TestImfInput(unittest.TestCase):
    '''
    Test reading, writing, and plotting from ImfInput files.
    '''
    def setUp(self):
        # Files to open:
        self.file_single = os.path.join(spacepy_testing.datadir,
                                        'pybats_test', 'imf_single.dat')
        self.file_multi = os.path.join(spacepy_testing.datadir,
                                       'pybats_test', 'imf_multi.dat')
        self.sing = pb.ImfInput(self.file_single)
        self.mult = pb.ImfInput(self.file_multi)

    # Known values:
    knownImfBz = [3, -10.]
    knownImfRho = [5., 15.]
    knownImfTemp = [.80E+05, 1.20E+05]
    knownImfIono = [4.99, 0.01]
    knownSubMilli = dt.datetime(2017, 9, 6, 16, 42, 37, 0)

    # Known calculated values
    knownCalcB = [3., 10.]
    knownCalcU = [406.201920231798, 703.5623639735]
    knownCalcP = [1.340968, 12.3201435]
    knownCalcAlf = [29.28687846, 56.36262388]
    knownCalcMa = [13.86975811, 12.4827823]
    knownCalcClock = [0.0, 180.0]
    knownCalcEps = [0.0, 5.5987714e-05]

    def tearDown(self):
        # Remove temporary files.
        for f in glob.glob('*.tmp'):
            os.remove(f)

    def testSubMillisec(self):
        '''
        Test case where sub-millisecond time values can create problems on
        read/write.
        '''
        # Create an IMF object from scratch, fill with zeros.
        imf = pb.ImfInput()
        for key in imf:
            imf[key] = [0]

        # Add a sub-millisecond time:
        imf['time'] = [dt.datetime(2017, 9, 6, 16, 42, 36, 999600)]

        # Write and test for non-failure on re-read:
        imf.write('testme.tmp')
        imf2 = pb.ImfInput('testme.tmp')

        # Test for floor of sub-millisecond times:
        self.assertEqual(self.knownSubMilli, imf2['time'][0])

    def testWrite(self):
        # Test that files are correctly written to file.

        from numpy.testing import assert_array_equal as assert_array

        # Save original file names:
        old_file_1 = self.sing.attrs['file']
        old_file_2 = self.mult.attrs['file']

        # Rename files, write:
        self.sing.attrs['file'] = './imf_sing.tmp'
        self.mult.attrs['file'] = './imf_mult.tmp'
        self.sing.write()
        self.mult.write()

        # Reopen files:
        sing = pb.ImfInput('./imf_sing.tmp')
        mult = pb.ImfInput('./imf_mult.tmp')

        # Ensure files were written correctly:
        for v in sing:
            assert_array(self.sing[v], sing[v])
        for v in mult:
            assert_array(self.mult[v], mult[v])

    def testOpen(self):
        # Test single fluid/default variable names:
        self.assertEqual(self.knownImfBz[0], self.sing['bz'][0])
        self.assertEqual(self.knownImfBz[-1], self.sing['bz'][-1])
        self.assertEqual(self.knownImfRho[0], self.sing['n'][0])
        self.assertEqual(self.knownImfRho[-1], self.sing['n'][-1])
        self.assertEqual(self.knownImfTemp[0], self.sing['t'][0])
        self.assertEqual(self.knownImfTemp[-1], self.sing['t'][-1])

        # Open and test multi-fluid/non-standard variable names:
        self.assertEqual(self.knownImfBz[0], self.mult['bz'][0])
        self.assertEqual(self.knownImfBz[-1], self.mult['bz'][-1])
        self.assertEqual(self.knownImfRho[0], self.mult['n'][0])
        self.assertEqual(self.knownImfTemp[0], self.mult['t'][0])
        self.assertEqual(self.knownImfTemp[-1], self.mult['t'][-1])
        self.assertEqual(self.knownImfIono[0], self.mult['IonoRho'][0])
        self.assertEqual(self.knownImfIono[-1], self.mult['IonoRho'][-1])

    def testCalcs(self):
        '''Test calculations'''

        # Perform calculations:
        self.sing.calc_pram()     # Ram pressure.
        self.sing.calc_alfmach()  # Alven mach number (includes calc_alf, _u)
        self.sing.calc_epsilon()  # Epsilon/Poynting flux (includes _b, _clock)

        # Check'em:
        self.assertEqual(self.knownCalcB[0], self.sing['b'][0])
        self.assertEqual(self.knownCalcB[1], self.sing['b'][-1])
        self.assertAlmostEqual(self.knownCalcU[0], self.sing['u'][0])
        self.assertAlmostEqual(self.knownCalcU[-1], self.sing['u'][-1])
        self.assertAlmostEqual(self.knownCalcP[0], self.sing['pram'][0])
        self.assertAlmostEqual(self.knownCalcP[-1], self.sing['pram'][-1])
        self.assertAlmostEqual(self.knownCalcAlf[0], self.sing['vAlf'][0])
        self.assertAlmostEqual(self.knownCalcAlf[-1], self.sing['vAlf'][-1])
        self.assertAlmostEqual(self.knownCalcMa[0], self.sing['machA'][0])
        self.assertAlmostEqual(self.knownCalcMa[-1], self.sing['machA'][-1])
        self.assertAlmostEqual(self.knownCalcClock[0], self.sing['clock'][0])
        self.assertAlmostEqual(self.knownCalcClock[-1], self.sing['clock'][-1])
        self.assertAlmostEqual(self.knownCalcEps[0], self.sing['epsilon'][0])
        self.assertAlmostEqual(self.knownCalcEps[-1], self.sing['epsilon'][-1])

    def testPlot(self):
        import matplotlib.pyplot as plt

        # Create plots, exercise plotting options.
        f1 = self.sing.quicklook()
        # Custom vars, default colors:
        f2 = self.sing.quicklook(plotvars=[['bx', 'by', 'bz'], 'n', 'v'])
        # Custom vars, empty color scheme:
        f3 = self.sing.quicklook(plotvars=[['bx', 'by', 'bz'], 'n', 'v'],
                                 colors=[])
        # Custom vars, nested but incomplete colors:
        f4 = self.mult.quicklook([['bx', 'by', 'bz'], ['SwRho', 'IonoRho'],
                                  'v'],
                                 colors=[['r', 'g', 'b'], ['orange', 'cyan']])
        # Custom vars, custom colors/shape mismatch, blank axes:
        f5 = self.mult.quicklook([['bx', 'by', 'bz'], ['ux', 'uy'], 'blah'],
                                 colors=['r', ['orange', 'cyan']])

        # Test figures and close:
        for f in (f1, f2, f3, f4, f5):
            self.assertTrue(isinstance(f, plt.Figure))
            plt.close(f)

    def testAppend(self):
        '''
        Test combining two files via timeseries_append
        '''

        # Combine two imf files, get size arrays before append:
        npts = self.mult['time'].size
        self.mult.timeseries_append(self.sing)

        # Check that the arrays were combined appropriately.
        for v in self.mult:
            if v in self.sing:
                self.assertEqual(self.mult['time'].size, self.mult[v].size)
            else:
                self.assertEqual(self.mult[v].size, npts)


class TestExtraction(unittest.TestCase):
    '''
    Test Extraction class by opening a file with known solution.
    '''
    def setUp(self):
        self.mhd = pbs.Bats2d(os.path.join(spacepy_testing.datadir,
                                           'pybats_test', 'z0_sine.out'))

    def testExtract(self):
        analytic = lambda x: 1.+.5*np.cos(x*np.pi/10.)
        extr = self.mhd.extract(range(-5, 6), [-8]*11)
        for x, rho in zip(extr['x'], extr['rho']):
            self.assertAlmostEqual(rho, analytic(x), 2)


class TestGitm(unittest.TestCase):
    '''
    Test opening GITM binary files, handling files.
    '''
    nVars = 13
    nLat = 18
    nLon = 18
    nAlt = 50
    vers = 4.03
    time = dt.datetime(2015, 3, 16, 20, 1, 8, 936000)
    shape = (18, 18)
    lat1 = 1.48352986

    def testOneFileBinary2D(self):
        '''
        Read a 2D file, reshape arrays, remove unused dimensions.
        '''
        # Open 2D file:
        f2d = gitm.GitmBin(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                      'gitm_2D.bin'))
        # Check some critical attributes/values:
        self.assertEqual(self.nVars, f2d.attrs['nVarsTotal'])
        self.assertEqual(self.nLat, f2d.attrs['nLat'])
        self.assertEqual(self.vers, f2d.attrs['version'])
        self.assertEqual(self.time, f2d.attrs['time'])
        self.assertEqual(self.shape, f2d['Longitude'].shape)
        self.assertAlmostEqual(self.lat1, f2d['Latitude'][0, -1], 6)
        self.assertAlmostEqual(-1*self.lat1, f2d['Latitude'][0, 0], 6)
        self.assertNotIn('dLat', f2d)
        self.assertNotIn('dLon', f2d)

    def testBinary2DtoDegrees(self):
        '''
        Read gitm binary file and calculate lat/lon in degrees
        '''
        # Open 2D file:
        f2d = gitm.GitmBin(
            os.path.join(spacepy_testing.datadir, 'pybats_test','gitm_2D.bin'),
            degrees=True
        )
        # Check some critical attributes/values:
        self.assertEqual(self.nVars, f2d.attrs['nVarsTotal'])
        self.assertEqual(self.nLat, f2d.attrs['nLat'])
        self.assertEqual(self.vers, f2d.attrs['version'])
        self.assertEqual(self.time, f2d.attrs['time'])
        self.assertEqual(self.shape, f2d['Longitude'].shape)
        self.assertAlmostEqual(self.lat1, f2d['Latitude'][0, -1], 6)
        self.assertAlmostEqual(-1 * self.lat1, f2d['Latitude'][0, 0], 6)
        self.assertIn('dLat', f2d)
        self.assertIn('dLon', f2d)
        self.assertEqual(self.nLat, len(f2d['dLat']))
        self.assertEqual(self.nLon, len(f2d['dLon']))
        self.assertAlmostEqual(np.rad2deg(self.lat1), f2d['dLat'][0, -1], 6)
        numpy.testing.assert_allclose(f2d['dLon'], np.rad2deg(f2d['Longitude']))

    def testBinaryOneVariable3D(self):
        '''
        Read a single variable from a 3D file given a full filename
        '''
        # Read file
        f3d = gitm.GitmBin([os.path.join(spacepy_testing.datadir, 'pybats_test',
                                        '3DALL_t021221_000000.bin')], varlist=3)

        # 3D files include ghost cells; 2 in each +/- direction. So +4 for each dim
        self.assertEqual(self.nLon + 4, f3d.attrs['nLon'])
        self.assertEqual(self.nLat + 4, f3d.attrs['nLat'])
        self.assertEqual(self.nAlt + 4, f3d.attrs['nAlt'])

        # We asked for variable with index 3. This should be Rho: total neutral density
        self.assertEqual(3, f3d.attrs['var_idxs']['Rho'])
        # Also check whether we found the correct number of variables
        self.assertEqual(40, f3d.attrs['nVarsTotal'])

        # Check the shape of Altitude & Rho:
        self.assertEqual((self.nLon + 4, self.nLat + 4, self.nAlt + 4),
                         f3d['Rho'].shape)
        self.assertEqual((self.nLon + 4, self.nLat + 4, self.nAlt + 4),
                         f3d['Altitude'].shape)

        # First Altitude (excl ghost cells) should be 100km
        numpy.testing.assert_allclose(np.zeros([self.nLon + 4, self.nLat + 4]) + 100e3,
                                      f3d['Altitude'][:, :, 2])

    def testVarList(self):
        '''
        Test the IndexError 'Variable out of range!'
        '''

        with self.assertRaises(IndexError) as cm:
            f2d = gitm.GitmBin(
                os.path.join(spacepy_testing.datadir,
                             'pybats_test',
                             # throw IndexError because of varlist
                             'gitm_2D.bin'), varlist=[1, 2, 100])
        self.assertTrue(str(cm.exception).startswith("Variable out of range!"))

    def test2DGlob(self):
        '''
        Glob two 2D GITM files
        '''
        
        f2ds = gitm.GitmBin(os.path.join(spacepy_testing.datadir, 'pybats_test',
                                      '2DANC*.bin'))
        self.assertEqual(2, len(f2ds.attrs['time']))
        numpy.testing.assert_array_equal(
            f2ds.attrs['time'],
            [dt.datetime(2024, 5, 10, 15, 30, 1),
             dt.datetime(2024, 5, 10, 15, 32, 3)],
        )
        self.assertEqual(
            '<GitmBin: files 2DANC_t240510_153001.bin, 2DANC_t240510_153203.bin>',
            repr(f2ds)
        )



class RamTests(unittest.TestCase):
    '''
    Tests for pybats.ram
    '''
    def setUp(self):
        super(RamTests, self).setUp()
        self.testfile = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                     'ramsat_test.nc')
        self.p_test = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                   'rampress_test.dat')
        self.p_test_noe = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                       'rampress_test_noe.dat')
        self.log_test_1 = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                       'log_ram_test1.log')
        self.log_test_2 = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                       'log_ram_test2.log')
        self.ionopot_nc3 = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                        'ram_iono_pot.nc')
        self.bplas_test = os.path.join(spacepy_testing.datadir, 'pybats_test',
                                       'bound_plasma_t000030.out')

    def tearDown(self):
        super(RamTests, self).tearDown()

    def test_RamSat_load(self):
        '''Test that RAM satellite netCDF will load'''
        data = ram.RamSat(self.testfile)

    def test_RamSat_contents_time(self):
        '''Test that start time attribute and Time variable are as expected'''
        data = ram.RamSat(self.testfile)
        self.assertEqual(data.starttime, dt.datetime(2012, 10, 29))
        tst = [dt.datetime(2012, 10, 29) + dt.timedelta(seconds=sc)
               for sc in [60, 120, 180]]
        numpy.testing.assert_array_equal(data['Time'], tst)

    def test_RamSat_contents_dims(self):
        '''Test for expected shape of loaded data array'''
        data = ram.RamSat(self.testfile)
        numpy.testing.assert_array_equal(data['FluxH+'].shape, [3, 72, 35])

    def test_RamSat_preserveFlux(self):
        '''Ensure that original flux is unchanged on calculating omni-flux'''
        data = ram.RamSat(self.testfile)
        flux_h = data['FluxH+'].copy()
        data.create_omniflux(check=False)
        numpy.testing.assert_array_equal(flux_h, data['FluxH+'])

    def test_RamSat_omni_pabin(self):
        '''Check that internal PA bin calc is consistent'''
        data = ram.RamSat(self.testfile)
        data.create_omniflux(check=False)
        omni1 = np.asarray(data['omniHe'].copy())
        origwid = np.asarray(data['pa_width'].copy())
        del data['pa_width']
        data.create_omniflux(check=False)
        omni2 = np.asarray(data['omniHe'])
        # test that calculated omni is close -- bin widths are
        # not fully recoverable from grid, so this is approximate
        numpy.testing.assert_allclose(omni1, omni2, rtol=1e-1)
        # and test that "pa_width" is consistent with simulation
        # (again, calculation from pa_grid isn't fully recovering
        # actual widths - so test is approximate)
        newwid = np.asarray(data['pa_width'])
        numpy.testing.assert_array_almost_equal(origwid, newwid, decimal=2)

    def test_RamSat_omnicalc_regress(self):
        '''Regression test for omni flux calculation'''
        data = ram.RamSat(self.testfile)
        # remove any precalculated omniflux
        rmkeys = [key for key in data if key.lower().startswith('omni')]
        for rmk in rmkeys:
            del data[rmk]
        regrH = np.array([0.0000000e+00, 1.4857327e+07, 1.4904620e+07,
                          1.4523555e+07, 1.3417377e+07, 1.1787100e+07,
                          9.8903560e+06, 8.0948140e+06, 6.6876425e+06,
                          5.7112065e+06, 5.0520345e+06, 4.5785050e+06,
                          4.2270450e+06, 3.9780850e+06, 3.8351362e+06,
                          3.7873392e+06, 3.9363230e+06, 4.0524422e+06,
                          2.9526408e+06, 9.0399219e+05, 5.2025672e+05,
                          2.4965306e+05, 9.1892180e+04, 3.0133383e+04,
                          1.6105718e+04, 1.4831358e+04, 1.7809768e+04,
                          2.2456926e+04, 2.5075262e+04, 2.3687787e+04,
                          1.8142951e+04, 1.0017233e+04, 3.8184448e+03,
                          1.1123656e+03, 2.2883945e+02],
                         dtype=np.float32)
        data.create_omniflux(check=False)
        testarr = np.array(data['omniH'][0].data)
        numpy.testing.assert_array_almost_equal(regrH, testarr)

    def test_RamSat_orbit_formatter(self):
        '''Test label variables are as expected'''
        data = ram.RamSat(self.testfile)
        tst_time = matplotlib.dates.date2num(dt.datetime(2012, 10, 29, 0, 2))
        fmtstr = data._orbit_formatter(tst_time, None)
        expected = '00:02 UT\n04:35 MLT\n-13.4$^{\\circ}$ MLat\nR=5.05 $R_{E}$'
        self.assertEqual(expected, fmtstr)

    def test_PressureFile_load(self):
        '''Make sure pressure file loads with no error'''
        data = ram.PressureFile(self.p_test)
        self.assertIn('aniHe', data)
        # single point checks
        self.assertAlmostEqual(data['pere'][0], 3.5930268833807135)
        self.assertAlmostEqual(data['perH'][0], 0.17925744886042114)
        self.assertAlmostEqual(data['total'][0], 2.615855029414899)

    def test_PressureFile_no_elec(self):
        '''Make sure pressure file loads with electrons turned off'''
        data = ram.PressureFile(self.p_test_noe)
        self.assertIn('aniH', data)
        self.assertIn('total', data)
        self.assertNotIn('pere', data)
        self.assertNotIn('pare', data)
        self.assertAlmostEqual(data['perH'][0], 0.17925744886042114)
        self.assertAlmostEqual(data['total'][0], 2.615855029414899)

    def test_pcolor_plot(self):
        '''Pcolor plot should not fail and should return known types'''
        import matplotlib.pyplot as plt
        data = ram.PressureFile(self.p_test)
        out = data.add_pcol_press('totH')
        self.assertTrue(isinstance(out[0], plt.Figure))
        self.assertTrue(isinstance(out[1], plt.Axes))
        self.assertTrue(isinstance(out[2], matplotlib.collections.QuadMesh))
        self.assertTrue(out[3] is None)

    def test_contour_plot(self):
        '''Contour plot should not fail and should return known types'''
        import matplotlib.pyplot as plt
        data = ram.PressureFile(self.p_test)
        out = data.add_cont_press('totH', add_cbar=True)
        self.assertTrue(isinstance(out[0], plt.Figure))
        self.assertTrue(isinstance(out[1], plt.Axes))
        self.assertTrue(isinstance(out[2], matplotlib.tri.TriContourSet))
        self.assertTrue(isinstance(out[3], matplotlib.colorbar.Colorbar))

    def test_logfile_ms(self):
        '''Load logfile and parse full time, incl. millisec'''
        log = ram.LogFile(self.log_test_1)
        # make sure we read all the lines
        self.assertEqual(len(log['time']), 4)
        # check that milliseconds were parsed and stored
        microsecs = [0, 0, 0, 1000]
        read_mus = [tt.microsecond for tt in log['time']]
        numpy.testing.assert_array_equal(microsecs, read_mus)

    def test_logfile_concat(self):
        '''Concatenate log files'''
        log = ram.LogFile(self.log_test_1)
        log2 = ram.LogFile(self.log_test_2)
        log.timeseries_append(log2)
        # make sure we read all the lines
        self.assertEqual(len(log['time']), 7)
        # check step numbers and order
        simstep = np.arange(60, 425, 60).astype(float)
        logstep = log['runtime']
        numpy.testing.assert_array_equal(simstep, logstep)

    def test_ionopot(self):
        '''Load IonoPot file (NC3) and access data'''
        iono = ram.IonoPotScb(self.ionopot_nc3)
        iono.calc_pot_drop()
        # check that ceqp has one entry per time
        self.assertEqual(iono['ceqp'].shape, iono['time'].shape)
        # regr. : test known value
        numpy.testing.assert_approx_equal(iono['PhiIono'][-1, -1, -1],
                                          -143.05573)

    def test_plasbound(self):
        '''Test reading functionality of PlasmaBoundary'''

        ref = {'lt': [1.0, 25.0], 'RhoH': [4.43352, 4.43352],
               'RhoSw': [7.66794, 7.66794], 'RhoO': [3.40865, 3.40865],
               'pH': [7.09995, 7.09995], 'pSw': [302.831, 302.831],
               'pO': [105.483, 105.483]}

        bnd = ram.PlasmaBoundary(self.bplas_test)

        for k in bnd.keys():
            self.assertAlmostEqual(bnd[k][0], ref[k][0], places=5)
            self.assertAlmostEqual(bnd[k][-1], ref[k][-1], places=5)

        self.assertEqual(bnd.attrs['elapsed'], 1800.0)
        self.assertEqual(bnd.attrs['time'], dt.datetime(2000, 1, 1, 0, 30))

    def test_boundplasgroup(self):
        '''Test reading/plotting functionality of PlasmaBoundaryGroup'''

        # Create a "group" of plasma boundary files:
        tstart = dt.datetime(2000, 1, 1, 0, 30)
        with open(self.bplas_test, 'r') as f:
            lines = f.readlines()
        tmpdirname = tempfile.mkdtemp()
        try:
            shutil.copy2(self.bplas_test, tmpdirname)
            for i in range(3):
                filename = os.path.join(tmpdirname, f"bound_plasma_t{30*(i+2):06d}.out")
                with open(filename, 'w') as f:
                    tnow = tstart + dt.timedelta(minutes=30*(i+2))
                    f.write(f"  {1800+30*(i+2):11.5E} {tnow:%Y %m %d %H %M %S}\n")
                    f.writelines(lines[1:])

            # Open file group:
            bnd = ram.BoundaryGroup(tmpdirname)
        finally:
            shutil.rmtree(tmpdirname)

        # Test values:
        self.assertEqual(bnd['time'][0], dt.datetime(2000, 1, 1, 0, 30))
        self.assertEqual(bnd['time'][-1], dt.datetime(2000, 1, 1, 2, 30))

        # Test plotting:
        result = bnd.add_ltut('RhoH')
        self.assertTrue(isinstance(result[0], plt.Figure))
        self.assertTrue(isinstance(result[1], plt.Axes))
        self.assertTrue(isinstance(result[2], matplotlib.collections.QuadMesh))
        self.assertTrue(isinstance(result[3], matplotlib.colorbar.Colorbar))

        result = bnd.add_ltut('RhoH', dolog=True)
        self.assertTrue(isinstance(result[0], plt.Figure))
        self.assertTrue(isinstance(result[1], plt.Axes))
        self.assertTrue(isinstance(result[2], matplotlib.collections.QuadMesh))
        self.assertTrue(isinstance(result[3], matplotlib.colorbar.Colorbar))


if __name__ == '__main__':
    unittest.main()
