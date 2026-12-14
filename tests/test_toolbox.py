#!/usr/bin/env python2.6
# -*- coding: utf-8 -*-

"""
Test suite for toolbox

Copyright 2010-2014 Los Alamos National Security, LLC.
"""

import builtins
import time, datetime
import glob, os, sys
import io
import shutil
import random
import re
import tempfile
import types
import unittest
from unittest import mock
import warnings
from contextlib import contextmanager

import numpy
from numpy import array
from numpy import inf
from scipy.stats import poisson

import spacepy_testing
import spacepy
import spacepy.coordinates
import spacepy.lib
import spacepy.time
import spacepy.toolbox as tb

__all__ = ['PickleAssembleTests', 'SimpleFunctionTests', 'TBTimeFunctionTests',
           'ArrayBinTests', 'TBPlotTests', 'UpdateTests']

@contextmanager
def mockRawInput(mock):
    original_raw_input = builtins.input
    builtins.input = lambda: mock
    yield
    builtins.input = original_raw_input

class PickleAssembleTests(unittest.TestCase):

    def setUp(self):
        super(PickleAssembleTests, self).setUp()

        D1 = {}
        D1['names'] = ['John', 'Joe', 'Joyce']
        D1['TAI'] = [1,2,3]
        D2 = D1.copy()
        D2['TAI'] = [4,5,6]
        D3 = D1.copy()
        D3['TAI'] = [7,8,9]
        self.D1 = D1
        self.D2 = D2
        self.D3 = D3
        self.all = {'names':['John', 'Joe', 'Joyce', 'John', 'Joe', 'Joyce', 'John', 'Joe', 'Joyce'],
                    'TAI':[1,2,3,4,5,6,7,8,9]}
        self.tempdir = tempfile.mkdtemp()

    def tearDown(self):
        super(PickleAssembleTests, self).tearDown()
        try:
            shutil.rmtree(self.tempdir)
        except OSError:
            pass

    def testSaveLoadPickle(self):
        """savePickle should write a pickle to disk and loadPickle should load it"""
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), self.D1)
        files = glob.glob(os.path.join(self.tempdir, '*.pkl'))
        self.assertTrue(os.path.join(self.tempdir, 'test_pickle_1.pkl') in files)
        DD = tb.loadpickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'))
        self.assertEqual(self.D1, DD)

    def testSaveLoadPickleCompress(self):
        """savePickle should write a pickle to disk and loadPickle should load it (compressed)"""
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), self.D1, compress=True)
        files = os.listdir(self.tempdir)
        self.assertTrue('test_pickle_1.pkl.gz' in files)
        self.assertFalse('test_pickle_1.pkl' in files)
        DD = tb.loadpickle(os.path.join(self.tempdir,'test_pickle_1.pkl'))
        self.assertEqual(self.D1, DD)
        DD = tb.loadpickle(os.path.join(self.tempdir,'test_pickle_1.pkl.gz'))
        self.assertEqual(self.D1, DD)
        # Save without specifying compression, make sure saves compressed
        # (because compressed file already exists)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), self.D1)
        files = os.listdir(self.tempdir)
        self.assertTrue('test_pickle_1.pkl.gz' in files)
        self.assertFalse('test_pickle_1.pkl' in files)

    def test_assemble(self):
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), self.D1)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_2.pkl'), self.D2)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_3.pkl'), self.D3)
        expected = self.all
        result = tb.assemble(os.path.join(self.tempdir, 'test_pickle_[1-3].pkl'), os.path.join(self.tempdir, 'test_all.pkl'), sortkey=None, verbose=False)
        for key in result:
            result[key] = result[key].tolist()
        self.assertEqual(expected, result)

    def test_assemble_time_coords(self):
        """Assemble with time and coordinates data"""
        D1 = {
            'time': spacepy.time.Ticktock(['2020-01-01', '2020-01-02'],
                                          dtype='ISO'),
            'coord': spacepy.coordinates.Coords([[1, 1, 0], [2, 1, 0]],
                                                'GSM', 'car')
        }
        D2 = {
            'time': spacepy.time.Ticktock(['2020-01-03', '2020-01-04'],
                                          dtype='ISO'),
            'coord': spacepy.coordinates.Coords([[0, 1, 0], [1, 0, 0]],
                                                'GSM', 'car')
        }
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), D1)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_2.pkl'), D2)
        result = tb.assemble(
            os.path.join(self.tempdir, 'test_pickle_[1-2].pkl'),
            os.path.join(self.tempdir, 'test_all.pkl'),
            sortkey=None, verbose=False)
        frompkl = tb.loadpickle(os.path.join(self.tempdir, 'test_all.pkl'))
        exp = spacepy.time.Ticktock([
                '2020-01-01', '2020-01-02', '2020-01-03', '2020-01-04'],
                                  dtype='ISO')
        # numpy testing methods don't work with ticktock's __eq__ operator
        self.assertTrue((result['time'] == exp).all())
        self.assertTrue((result['time'] == frompkl['time']).all())
        expected = spacepy.coordinates.Coords([[1, 1, 0], [2, 1, 0], [0, 1, 0],
                                               [1, 0, 0]], 'GSM', 'car')
        numpy.testing.assert_array_equal(result['coord'].data, expected.data)
        numpy.testing.assert_array_equal(result['coord'].data,
                                         frompkl['coord'].data)
        self.assertEqual(result['coord'].dtype, expected.dtype)
        self.assertEqual(result['coord'].dtype, frompkl['coord'].dtype)
        self.assertEqual(result['coord'].sysaxes, expected.sysaxes)
        self.assertEqual(result['coord'].sysaxes, frompkl['coord'].sysaxes)

    def test_assemble_sorted(self):
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), self.D1)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_2.pkl'), self.D2)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_3.pkl'), self.D3)
        # Manually sort expected by 'names'
        expected = {'names': sorted(self.all['names']),
                    'TAI': [val for _, val in
                            sorted(zip(self.all['names'], self.all['TAI']))]}
        result = tb.assemble(
            os.path.join(self.tempdir,'test_pickle_[1-3].pkl'),
            os.path.join(self.tempdir, 'test_all.pkl'),
            sortkey="names", verbose=False
        )
        for key in result:
            result[key] = result[key].tolist()
        self.assertEqual(expected, result)

    def test_assemble_sorted_time(self):
        """Test assemble with a ticktock as sort key"""
        D1 = {
            'time': spacepy.time.Ticktock(['2020-01-03', '2020-01-02'],
                                          dtype='ISO'),
            'val': numpy.array([1, 2]),
        }
        D2 = {
            'time': spacepy.time.Ticktock(['2020-01-04', '2020-01-01'],
                                          dtype='ISO'),
            'val': numpy.array([3, 4]),
        }
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_1.pkl'), D1)
        tb.savepickle(os.path.join(self.tempdir, 'test_pickle_2.pkl'), D2)
        result = tb.assemble(
            os.path.join(self.tempdir, 'test_pickle_[1-2].pkl'),
            os.path.join(self.tempdir, 'test_all.pkl'),
            sortkey='time', verbose=False)
        numpy.testing.assert_array_equal(
            result['val'], [4, 2, 1, 3])
        numpy.testing.assert_array_equal(
            result['time'].ISO,
            [f'2020-01-0{d}T00:00:00' for d in range(1, 5)])


class SimpleFunctionTests(unittest.TestCase):

    def test_humansort(self):
        """human_sort should give known answers"""
        dat = ['1.10', '1.2', '1.3', '1.20']
        self.assertEqual(
            ['1.2', '1.3', '1.10', '1.20'],
            tb.human_sort(dat))
        dat = ['r1.txt', 'r10.txt', 'r2.txt']
        dat.sort() # Standard Python sort
        self.assertEqual(['r1.txt', 'r10.txt', 'r2.txt'], dat)
        self.assertEqual(['r1.txt', 'r2.txt', 'r10.txt'],
                         tb.human_sort(dat))
        dat = [5, 1, 3, -1]
        self.assertEqual([-1, 1, 3, 5], tb.human_sort(dat))

    def test_indsFromXrange(self):
        """indsFromXrange should have known result"""
        foo = range(23, 39)
        self.assertEqual([23, 39], tb.indsFromXrange(foo))
        foo = range(5)
        self.assertEqual([0, 5], tb.indsFromXrange(foo))

    def test_indsFromXrange_zerolen(self):
        """indsFromXrange with zero length range"""
        foo = range(20, 20)  # empty
        self.assertEqual([20, 20], tb.indsFromXrange(foo))

    def test_interweave(self):
        """interweave should have known result"""
        a = numpy.arange(5)
        b = numpy.arange(5, 10)
        numpy.testing.assert_equal(numpy.vstack((a,b)).reshape((-1,),order='F'),
                                   tb.interweave(a, b))
        numpy.testing.assert_equal(array([0, 5, 1, 6, 2, 7, 3, 8, 4, 9]),
                                   tb.interweave(a, b))

    def test_getNamedPath(self):
        """getNamedPath should have known result"""
        curloc = spacepy_testing.testsdir
        tmpdir = os.path.join(curloc, 'tmp', 'test1', 'test2')
        os.makedirs(tmpdir)
        ans = ['tests', 'tmp', 'test1']
        os.chdir(tmpdir)
        res = tb.getNamedPath('test1').split(os.path.sep)[-3:]
        self.assertEqual(ans[0], res[0][0:len(ans[0])])
        self.assertEqual(ans[1], res[1][0:len(ans[0])])
        self.assertEqual(res[0],
                         tb.getNamedPath(res[0]).split(os.path.sep)[-1])
        os.chdir(curloc)
        os.removedirs(tmpdir)

    def test_getNamedPath_badInput(self):
        """getNamedPath should return None if directory does not exist"""
        import string, random
        len_fn = 16 #should be exceedingly unlikely to exist...
        dname = ''.join(random.choice(string.ascii_uppercase +
                        string.digits) for _ in range(len_fn))
        res = tb.getNamedPath(dname)
        self.assertTrue(res is None)

    def test_progressbar(self):
        """progressbar shouldhave a known output"""
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        self.assertEqual(tb.progressbar(0, 1, 100), None)
        self.assertEqual(tb.progressbar(100, 1, 100), None)
        result = output.getvalue()
        output.close()
        self.assertEqual(result, "\rDownload Progress ...0%"
                         "\rDownload Progress ...100%\n")
        sys.stdout = realstdout

    def test_progressbar_bigblock(self):
        """progressbar should not go over 100% with big blocks"""
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        try:
            for i in range(4):
                self.assertEqual(tb.progressbar(i, 100, 205), None)
            result = output.getvalue()
        finally:
            sys.stdout = realstdout
            output.close()
        self.assertEqual(
            result,
            "\rDownload Progress ...0%"
            "\rDownload Progress ...49%"
            "\rDownload Progress ...98%"
            "\rDownload Progress ...100%"
            "\n"
        )

    def test_query_yes_no(self):
        """query_yes_no should return known strings for known input"""
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        try:
            with mockRawInput('y'):
                self.assertEqual(tb.query_yes_no('yes?'), 'yes')
            with mockRawInput('n'):
                self.assertEqual(tb.query_yes_no('no?'), 'no')
            with mockRawInput(''):
                self.assertEqual(tb.query_yes_no('no?', default='no'), 'no')
        finally:
            result = output.getvalue()
            output.close()
            sys.stdout = realstdout
        self.assertEqual(
            "yes? [Y/n] no? [Y/n] no? [y/N] ",
            result)

    def test_query_yes_no_badDefault(self):
        """query_yes_no should return error for bad args"""
        self.assertRaises(ValueError, tb.query_yes_no, '', default='bad')

    def test_query_yes_no_bad_choice(self):
        """query_yes_no with an invalid choice"""
        realstdout = sys.stdout
        output = io.StringIO()
        realstdin = sys.stdin
        input_ = io.StringIO("z\ny\n")
        sys.stdout = output
        sys.stdin = input_
        try:
            self.assertEqual(tb.query_yes_no('no?', default='no'), 'yes')
        finally:
            result = output.getvalue()
            output.close()
            input_.close()
            sys.stdout = realstdout
            sys.stdin = realstdin
        self.assertEqual(
            "no? [y/N] Please respond with 'yes' or 'no' (or 'y' or 'n').\n"
            "no? [y/N] ",
            result)

    def test_mlt2rad(self):
        """mlt2rad should have known output for known input"""
        self.assertAlmostEqual(-2.8797932657906435, tb.mlt2rad(1))
        self.assertAlmostEqual(3.6651914291880918, tb.mlt2rad(26))
        val = tb.mlt2rad([1, 2])
        ans = [-2.8797932657906435, -2.6179938779914944]
        numpy.testing.assert_almost_equal(val, ans)
        self.assertAlmostEqual(0.26179938779914941, tb.mlt2rad(1, midnight=True))
        self.assertAlmostEqual(6.8067840827778854, tb.mlt2rad(26, midnight=True))
        val = tb.mlt2rad([1, 2], midnight=True)
        ans = [0.26179938779914941, 0.52359877559829882]
        numpy.testing.assert_almost_equal(val, ans)

    def test_interpol_baddata(self):
        """interpol should give known results in presence of fill values"""
        ans = array([0.5, 1.5, 2.5, 3.5, 4.5])
        x = numpy.arange(10)
        y = numpy.arange(10)
        numpy.testing.assert_almost_equal(ans, tb.interpol(numpy.arange(5)+0.5, x, y))
        # now test with baddata
        ans = numpy.ma.masked_array([0.5, 1.5, 2.5, 3.5, 4.5],
                                    mask=[False, True, True, False, False],
                                    fill_value=1e+20)
        numpy.testing.assert_almost_equal(ans, tb.interpol(numpy.arange(5)+0.5, x, y, baddata=2))
        # test with baddata at end of array
        ans = array([1.0, 9.0])
        numpy.testing.assert_almost_equal(ans, tb.interpol([-1, 12], x, y, baddata=0))

    def test_interpol_keywords(self):
        """Interpol should give known results with hour and lon keyword wrapping"""
        # test wrap hour
        y = list(range(24))*2
        x = list(range(len(y)))
        real_ans = numpy.ma.masked_array([1.5, 10.5, 23.5],
                                         mask=False,
                                         fill_value=1e+20)
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 23.5], x, y, wrap='hour'))
        real_ans = numpy.ma.masked_array([1.5, 10.5, 1.5],
                                         mask=False, fill_value=1e+20)
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 1.5], x, y))  # as a regression don't need wrap
        # test wrap lon
        y = list(range(360))*2
        x = list(range(len(y)))
        real_ans = numpy.ma.masked_array([1.5, 10.5, 359.5],
                                         mask=False, fill_value=1e+20)
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 359.5], x, y, wrap='lon'))
        real_ans = numpy.ma.masked_array([1.5, 10.5, 10.5],
                                         mask=False, fill_value=1e+20)
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 370.5], x, y)) # as a regression don't need wrap

    def test_interpol_arb(self):
        """Interpol should give known results for arbitrary float/int wrapping"""
        # test wrap arb
        y = list(range(14))*2
        x = list(range(len(y)))
        real_ans = [1.5, 10.5, 13.5]
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 13.5], x, y, wrap=14).compressed())
        real_ans = [1.5, 10.5, 1.5]
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 15.5], x, y)) # as a regression don't need wrap
        # and test wrap with a float
        real_ans = [1.5, 10.5, 13.5]
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 13.5], x, y, wrap=14.0).compressed())
        # test wrap lon using 360.0 as input
        y = list(range(360))*2
        x = list(range(len(y)))
        real_ans = numpy.ma.masked_array([1.5, 10.5, 359.5],
                                         mask=False, fill_value=1e+20)
        numpy.testing.assert_almost_equal(real_ans, tb.interpol([1.5, 10.5, 359.5], x, y, wrap=360.0))

    def test_normalize(self):
        """normalize should give known results, default range"""
        numpy.testing.assert_array_almost_equal(array([0.0, 0.5, 1.0]), tb.normalize(array([1,2,3])))

    def test_normalize_small(self):
        """normalize should give known results, smaller range"""
        numpy.testing.assert_array_almost_equal(array([0.1 , 0.45, 0.8 ]), tb.normalize(array([1,2,3]), low=0.1, high=0.8))

    def test_normalize_large(self):
        """normalize should give known results, larger range"""
        numpy.testing.assert_array_almost_equal(array([1.0, 6.0, 11.0]), tb.normalize(array([1,2,3]), low=1, high=11))

    def test_normalize_nan(self):
        """normalize should give known results, larger range with nan"""
        numpy.testing.assert_array_almost_equal(array([1.0, 6.0, 11.0,numpy.nan]), tb.normalize(array([1,2,3,numpy.nan]),
                                                                                   low=1, high=11))
        numpy.testing.assert_array_almost_equal(array([1.0, 6.0, numpy.nan, 11.0]), tb.normalize(array([1,2,numpy.nan, 3,]),
                                                                                    low=1, high=11))

    def test_medAbsDev(self):
        """medAbsDev should return a known range for given random input"""
        data = numpy.random.normal(0, 1, 100000)
        real_ans = 0.7
        ans = tb.medAbsDev(data)
        self.assertAlmostEqual(ans, real_ans, places=1)

    def test_medAbsDev_scale(self):
        """medAbsDev should return a known range for given random input"""
        data = numpy.random.normal(0, 1, 100000)
        real_ans = 0.7*1.4826
        ans = tb.medAbsDev(data, scale=True)
        self.assertAlmostEqual(ans, real_ans, places=1)

    def test_binHisto(self):
        """binHisto should return know answer for known input"""
        input = list(range(0, 101))
        real_ans = (21.47300748096567, 5.0)
        ans = tb.binHisto(input)
        self.assertEqual(ans, real_ans)
        numpy.testing.assert_almost_equal(tb.binHisto([100]*10), (3.3333333333333335, 3.0))
        numpy.testing.assert_almost_equal(tb.binHisto([100]), (1.0, 1.0))
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        numpy.testing.assert_almost_equal(tb.binHisto([100], verbose=True), (1.0, 1.0))
        result = output.getvalue()
        output.close()
        self.assertEqual(result, "Used sqrt rule\n")
        sys.stdout = realstdout
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        numpy.testing.assert_almost_equal(tb.binHisto([90, 100]*10, verbose=True), (7.3680629972807736, 1.0))
        result = output.getvalue()
        output.close()
        self.assertEqual(result, "Used F-D rule\n")
        sys.stdout = realstdout

    def testBootHisto(self):
        """Bootstrap histogram known output for known input"""
        numpy.random.seed(28420)
        data = numpy.random.randn(1000)
        bin_edges, ci_low, ci_high, sample = spacepy.toolbox.bootHisto(
            data, n=1000, seed=28420)
        numpy.testing.assert_allclose(
            [-3.17371804, -2.40693385, -1.64014966, -0.87336547,
             -0.10658127, 0.66020292,  1.42698711,  2.1937713 ,
             2.9605555 ,  3.72733969, 4.49412388],
            bin_edges, rtol=1e-5)
        numpy.testing.assert_equal(
            [  7,  45, 149, 283, 272, 162,  71,   9,   0,   2], sample)
        #This is a very coarse chunk-check to allow for variations in
        #RNGs; by using the same seed it should be deterministic on a
        #given RNG. Values from 100000 iterations
        numpy.testing.assert_allclose(
            [3.,  35., 131., 260., 249., 143.,  58.,   4.,   0.,   0.],
            ci_low, atol=2, rtol=1e-2)
        numpy.testing.assert_allclose(
            [12.,  56., 168., 307., 295., 181.,  85.,  14.,   0.,   5.],
            ci_high, atol=2, rtol=1e-2)

    def testBootHistoBins(self):
        """Bootstrap histogram known output for known input, specify bins"""
        numpy.random.seed(28420)
        data = numpy.random.randn(1000)
        bin_edges, ci_low, ci_high, sample = spacepy.toolbox.bootHisto(
            data, n=1000, seed=28420, bins=numpy.arange(-5., 6.))
        numpy.testing.assert_array_equal(
            [-5., -4, -3, -2, -1, 0, 1, 2, 3, 4, 5],
            bin_edges)
        numpy.testing.assert_equal(
            [  0,   2,  18, 143, 358, 328, 131,  18,   1,   1], sample)
        #Chunk-check as above
        numpy.testing.assert_allclose(
            [ 0.,  0., 11.,  125.,  333.,  304.,  114., 11.,  0.,  0.],
            ci_low, atol=2, rtol=1e-2)
        numpy.testing.assert_allclose(
            [ 0.,  5., 25.,  161.,  383.,  353.,  149., 25.,  3.,  3.],
            ci_high, atol=2, rtol=1e-2)

    def test_logspace(self):
        """logspace should return know answer for known input"""
        try:
            from matplotlib.dates import date2num
        except ImportError: # just pass if matplotlib is not installed
            return
        real_ans = array([   1.        ,    3.16227766,   10.        ,   31.6227766 ,  100.        ])
        numpy.testing.assert_almost_equal(real_ans, tb.logspace(1, 100, 5) , 4)
        t1 = datetime.datetime(2000, 1, 1)
        t2 = datetime.datetime(2000, 1, 2)
        real_ans = [datetime.datetime(1999, 12, 31, 23, 59, 59, 999989),
            datetime.datetime(2000, 1, 1, 2, 39, 59, 994207),
            datetime.datetime(2000, 1, 1, 5, 19, 59, 989762),
            datetime.datetime(2000, 1, 1, 7, 59, 59, 986897),
            datetime.datetime(2000, 1, 1, 10, 39, 59, 985369),
            datetime.datetime(2000, 1, 1, 13, 19, 59, 985431),
            datetime.datetime(2000, 1, 1, 15, 59, 59, 986830),
            datetime.datetime(2000, 1, 1, 18, 39, 59, 989808),
            datetime.datetime(2000, 1, 1, 21, 19, 59, 994124),
            datetime.datetime(2000, 1, 2, 0, 0, 0, 30)]
        ans = tb.logspace(t1, t2, 10)
        numpy.testing.assert_almost_equal(date2num(real_ans), date2num(ans) , 4)

    def test_linspace(self):
        """linspace should return know answer for known input"""
        try:
            from matplotlib.dates import date2num
        except ImportError:  # just pass if matplotlib is not installed
            return
        # should exactly match here since it is the same
        numpy.testing.assert_equal(tb.linspace(10, 100, 200), numpy.linspace(10,100, 200))
        t1 = datetime.datetime(2000, 1, 1)
        t2 = datetime.datetime(2000, 1, 10)
        real_ans = [datetime.datetime(2000, 1, 1, 0, 0),
             datetime.datetime(2000, 1, 3, 6, 0),
             datetime.datetime(2000, 1, 5, 12, 0),
             datetime.datetime(2000, 1, 7, 18, 0),
             datetime.datetime(2000, 1, 10, 0, 0)]
        ans = tb.linspace(t1, t2, 5)
        numpy.testing.assert_almost_equal(date2num(real_ans), date2num(ans) , 4)

    def test_linspace_bug(self):
        """This catches a linspace datetime bug with 0-d arrays (regression)"""
        try:
            from matplotlib.dates import date2num
        except ImportError:  # just pass if matplotlib is not installed
            return
        t1 = numpy.array(datetime.datetime(2000, 1, 1))
        t2 = numpy.array(datetime.datetime(2000, 1, 10))
        real_ans = [datetime.datetime(2000, 1, 1, 0, 0),
             datetime.datetime(2000, 1, 3, 6, 0),
             datetime.datetime(2000, 1, 5, 12, 0),
             datetime.datetime(2000, 1, 7, 18, 0),
             datetime.datetime(2000, 1, 10, 0, 0)]
        ans = tb.linspace(t1, t2, 5)
        numpy.testing.assert_almost_equal(date2num(real_ans), date2num(ans) , 4)

    def test_pmm(self):
        """pmm should give known output for known input"""
        data = [[1,3,5,2,5,6,2], array([5,9,23,24,6]), [6,23,12,67.34] ]
        real_ans = [[[1,6]], [[5, 24]], [[6, 67.34]]]
        for i, val in enumerate(real_ans):
            self.assertEqual(val, tb.pmm(data[i]))
        self.assertEqual([[1, 6], [5, 24], [6.0, 67.340000000000003]], tb.pmm(*data) )

    def test_pmm_object(self):
        """Test pmm handling of object arrays"""
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore', 'pmm: Unable to exclude non-finite',
                RuntimeWarning)
            data = [array([5,9,23,24,6]).astype(object),
                    [datetime.datetime(2000, 3, 1, 0, 1), datetime.datetime(2000, 2, 28), datetime.datetime(2000, 3, 1)],
                    numpy.array(['foo', 'bar', 'baz'], dtype=object),
                    ]
            real_ans = [[[5, 24]],
                        [[datetime.datetime(2000, 2, 28), datetime.datetime(2000, 3, 1, 0, 1)]],
                        [['bar', 'foo']],
            ]
            for i, val in enumerate(real_ans):
                self.assertEqual(val, tb.pmm(data[i]))

    def test_pmm_list_str(self):
        """Test pmm with list of str input"""
        data = ['foo', 'bar', 'qux']
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore', 'pmm: Unable to exclude non-finite',
                RuntimeWarning)
            ans = tb.pmm(data)
        self.assertEqual([['bar', 'qux']], ans)

    def test_rad2mlt(self):
        """rad2mlt should give known answers (regression)"""
        real_ans = array([ -6.        ,  -4.10526316,  -2.21052632,  -0.31578947,
         1.57894737,   3.47368421,   5.36842105,   7.26315789,
         9.15789474,  11.05263158,  12.94736842,  14.84210526,
        16.73684211,  18.63157895,  20.52631579,  22.42105263,
        24.31578947,  26.21052632,  28.10526316,  30.        ])
        numpy.testing.assert_almost_equal(real_ans, tb.rad2mlt(numpy.linspace(-numpy.pi*1.5, numpy.pi*1.5, 20)))
        real_ans = array([  6.        ,   7.89473684,   9.78947368,  11.68421053,
        13.57894737,  15.47368421,  17.36842105,  19.26315789,
        21.15789474,  23.05263158,  24.94736842,  26.84210526,
        28.73684211,  30.63157895,  32.52631579,  34.42105263,
        36.31578947,  38.21052632,  40.10526316,  42.        ])
        numpy.testing.assert_almost_equal(real_ans, tb.rad2mlt(numpy.linspace(-numpy.pi*1.5, numpy.pi*1.5, 20), midnight=True))


    def testIntSolve(self):
        """Find function input to give a desired integral value"""
        inputs = [[lambda x: x**2, 1, 0, 1000],
                  [lambda x: x / 2, 4, 0, 100],
                  [lambda x: numpy.exp(-(x ** 2) / (2 * 5 ** 2)) / \
                          (5 * numpy.sqrt(2 * numpy.pi)), 0.6, -inf, inf],
                  [lambda x: numpy.exp(-(x ** 2) / (2 * 5 ** 2)) / \
                          (5 * numpy.sqrt(2 * numpy.pi)), 0.6],
                  ]
        outputs = [3.0 ** (1.0 / 3),
                   4,
                   1.266735515678999,
                   1.266735515678999,
                   ]
        for (input, output) in zip(inputs, outputs):
            self.assertAlmostEqual(output,
                                   tb.intsolve(*input),
                                   places=6)

    def testIntSolveWarning(self):
        """intsolve warns when it doesn't converge"""
        with spacepy_testing.assertWarns(
                self, message='Difference between desired value and actual',
                category=UserWarning):
            ans = tb.intsolve(lambda x: x**2, 1, 0, 5, maxit=10)
        self.assertAlmostEqual(3.0 ** (1.0 / 3), ans, places=2)

    def testDistToList(self):
        """Convert probability distribution to list of values"""
        inputs = [[lambda x: x, 10, 0, 10],
                  [lambda x: numpy.exp(-(x ** 2) / (2 * 5 ** 2)) / \
                   (5 * numpy.sqrt(2 * numpy.pi)), 20],
                  ]
        outputs = [[2.2360679774998005,
                    3.8729833462074126,
                    5.0,
                    5.91607978309959,
                    6.708203932499401,
                    7.416198487095684,
                    8.06225774829855,
                    8.66025403784434,
                    9.219544457292841,
                    9.746794344808976],
                   [-9.799819946289062, -7.197657585144043,
                    -5.751746901776642, -4.672946454957128,
                    -3.777075132355094, -2.9888006299734116,
                    -2.268810950219631, -1.5931968204677105,
                    -0.9455921351909637, -0.31353388726711273,
                    0.3135339021682739, 0.9455921053886414,
                    1.5931968688964844, 2.268810987472534,
                    2.988800525665283, 3.7770752906799316,
                    4.672946453094482, 5.751747131347656,
                    7.197657346725464, 9.799819946289062]
                   ]
        for (input, output) in zip(inputs, outputs):
            numpy.testing.assert_almost_equal(output, tb.dist_to_list(*input))

    def testBinCenterToEdges(self):
        """Convert a set of bin centers to bin edges"""
        inputs = [[1, 2, 3, 4, 5],
                  [12.4, 77, 100],]
        outputs = [[0.5, 1.5, 2.5, 3.5, 4.5, 5.5],
                   [-19.9, 44.7, 88.5, 111.5],]
        for i, val in enumerate(inputs):
            numpy.testing.assert_almost_equal(outputs[i], tb.bin_center_to_edges(val))

    def testBinEdgesToCenterToEdges_datetimeroundtrip(self):
        """Convert a set of datetime bin edges to centers and back to bin edges"""
        inputs = [datetime.datetime(2012,9,3,n) for n in range(10)]
        computedOut = tb.bin_edges_to_center(inputs)
        roundtripResults = tb.bin_center_to_edges(computedOut)
        self.assertTrue((inputs == roundtripResults).all())

    def testBinEdgesToCenter(self):
        """Convert a set of bin edges to bin centers"""
        inputs = [[1, 2, 3, 4, 5],
                  [1,2,3,7,10,20],
                  ]
        outputs = [[1.5, 2.5, 3.5, 4.5],
                   [1.5, 2.5, 5, 8.5, 15],]
        for i, val in enumerate(inputs):
            numpy.testing.assert_almost_equal(outputs[i], tb.bin_edges_to_center(val))

    def test_hypot(self):
        """hypot should have known output, call Python or C (as default)"""
        invals = [ [3, 4], list(range(3, 6)), list(range(3,10)), [-1,2,3] ]
        ans = [ 5, 7.0710678118654755, 16.73320053068151, 3.7416573867739413 ]
        for i, tst in enumerate(invals):
            self.assertAlmostEqual(ans[i], tb.hypot(*tst))
        for i, tst in enumerate(invals):
            self.assertAlmostEqual(ans[i], tb.hypot(tst))
        self.assertEqual(5.0, tb.hypot(5.0))
        # Same as first set of inputs but explicitly np arrays
        invals = [numpy.asarray([3, 4]), numpy.array([3., 4.]),
                  numpy.arange(3, 6), numpy.arange(3, 10),
                  numpy.asarray([-1, 2, 3])]
        ans = [5, 5.,
               7.0710678118654755, 16.73320053068151,
               3.7416573867739413]
        for i, tst in enumerate(invals):
            self.assertAlmostEqual(ans[i], tb.hypot(*tst))
        for i, tst in enumerate(invals):
            self.assertAlmostEqual(ans[i], tb.hypot(tst))
        # Few tests of array subclasses
        invals = [spacepy.dmarray([3, 4]), spacepy.dmarray([3., 4.]),
                  spacepy.dmarray([-1, 2, 3])]
        ans = [5, 5.,
               3.7416573867739413]
        for i, tst in enumerate(invals):
            self.assertAlmostEqual(ans[i], tb.hypot(*tst))

    @unittest.skipUnless(spacepy.lib.have_libspacepy, 'libspacepy not found')
    def test_hypot_python(self):
        """Explicitly call Python version of hypot if had C before"""
        try:
            spacepy.lib.have_libspacepy = False
            self.test_hypot() # Repeat tests without the C code
        finally:
            spacepy.lib.have_libspacepy = True

    def testThreadJob(self):
        """Multithread the square of an array"""
        numpy.random.seed(0)
        a = numpy.random.randint(0, 100, [1000000])
        b = numpy.empty([1000000], dtype='int64')
        expected = a ** 2
        def targ(ina, outa, start, count):
            outa[start:start + count] = ina[start:start + count] ** 2
        tb.thread_job(len(a), 0, targ, a, b)
        self.assertEqual(list(expected), list(b))

    def testThreadMap(self):
        """Multithread summing a bunch of arrays"""
        numpy.random.seed(0)
        inputs = [numpy.random.randint(0, 100, [100000]) for i in range(100)]
        totals = tb.thread_map(numpy.sum, inputs)
        expected = [numpy.sum(i) for i in inputs]
        self.assertEqual(expected, totals)

    def test_dictree(self):
        """dictree has known output (None)"""
        a = {'a':1, 'b':2, 'c':{'aa':11, 'bb':22}}
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        self.assertEqual(tb.dictree(a), None)
        self.assertEqual(tb.dictree(a, attrs=True), None)
        self.assertEqual(tb.dictree(a, verbose=True), None)
        sys.stdout = realstdout
        result = output.getvalue()
        output.close()
        self.assertRaises(TypeError, tb.dictree, 'bad')
        expected = """+
|____a
|____b
|____c
     |____aa
     |____bb
+
|____a
|____b
|____c
     |____aa
     |____bb
+
|____a (int)
|____b (int)
|____c (dict [2])
     |____aa (int)
     |____bb (int)
"""
        self.assertEqual(expected, result)

    def test_dictree_levels(self):
        """dictree with specified max number of levels"""
        a = {'a': 1, 'b': 2,
             'c':{'aa': 11, 'bb': 22, 'cc': { 'aaa': 111, 'bbb': 222}}}
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        self.assertIs(tb.dictree(a, verbose=True, levels=2), None)
        sys.stdout = realstdout
        result = output.getvalue()
        output.close()
        expected = """+
|____a (int)
|____b (int)
|____c (dict [3])
     |____aa (int)
     |____bb (int)
     |____cc (dict [2])
"""
        self.assertEqual(expected, result)
        result = tb.dictree(a, verbose=True, levels=2, print_out=False)
        self.assertEqual(expected, result)

    def test_dictree_dmarray(self):
        """dictree with dmarray"""
        a = spacepy.SpaceData(
            {'a': 1, 'b': 2,
             'c': spacepy.dmarray([[1, 2, 3], [4, 5, 6]],
                                  attrs={'foo': 'bar'})},
            attrs={'test': 99})
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        self.assertIs(tb.dictree(a, verbose=True, attrs=True), None)
        sys.stdout = realstdout
        result = output.getvalue()
        output.close()
        expected = """+
:|____test (int)
|____a (int)
|____b (int)
|____c (spacepy.datamodel.dmarray (2, 3))
    :|____foo (str [3])
"""
        self.assertEqual(expected, result)

    def test_geomspace(self):
        """geomspace should give known output"""
        ans = [1, 10, 100, 1000]
        numpy.testing.assert_array_equal(tb.geomspace(1, 10, 1000), ans)
        ans = [1, 10.0, 100.0]
        numpy.testing.assert_almost_equal(tb.geomspace(1, stop = 100, num=3), ans)
        ans = [1, 10, 100]
        numpy.testing.assert_array_equal(tb.geomspace(1, ratio = 10, num=3), ans)
        # there was a rounding issue that this test catches
        ans = [1, 3.1622776601683795, 10.000000000000002]
        numpy.testing.assert_almost_equal(tb.geomspace(1, stop = 10, num=3), ans)

    def test_isview(self):
        """isview should have known output"""
        a = numpy.arange(100)
        b = a[0:10]
        self.assertTrue(tb.isview(b))
        self.assertFalse(tb.isview(a))
        self.assertFalse(tb.isview([1, 2, 3]))
        numpy.testing.assert_array_equal(tb.isview(a, [1,2,3]), [False, False]) # a bit of a pathological case
        numpy.testing.assert_array_equal(tb.isview(b, a), [True, True])
        numpy.testing.assert_array_equal(tb.isview(b, a[2:]), [True, False])
        numpy.testing.assert_array_equal(tb.isview(a, a), [False, False])
        numpy.testing.assert_array_equal(tb.isview(a[:], a), [True, True])
        numpy.testing.assert_array_equal(tb.isview([1,2,3], 4), [False, False])

    def test_do_with_timeout(self):
        """Check for timeout"""
        def testfunc(x):
            time.sleep(1)
            return x + 1
        self.assertEqual(6, tb.do_with_timeout(2.0, testfunc, 5))
        self.assertRaises(tb.TimeoutError, tb.do_with_timeout,
                          0.5, testfunc, 5)

    def test_do_with_timeout_exception(self):
        """Check for timeout"""
        def testfunc(x):
            foo = ['hi', 'there']
            return foo[x]
        self.assertRaises(IndexError, tb.do_with_timeout,
                          0.5, testfunc, 5)

    def test_unique_columns(self):
        """Make sure unique_columns gives the expected answers"""
        a = numpy.array([[1, 1, 1, 0, 0, 0],
                            [0, 1, 1, 1, 0, 0],
                            [0, 1, 1, 1, 0, 0],
                            [1, 1, 1, 0, 0, 0],
                            [1, 1, 1, 1, 1, 0]])
        ans1 = numpy.array([[0, 1, 1, 1, 0, 0],
                            [1, 1, 1, 0, 0, 0],
                            [1, 1, 1, 1, 1, 0]])
        ans0 = numpy.array([[0, 0, 0, 0, 0],
                            [0, 0, 0, 0, 1],
                            [0, 1, 1, 0, 1],
                            [1, 0, 0, 1, 1],
                            [1, 1, 1, 1, 1]])
        numpy.testing.assert_array_equal(ans1, tb.unique_columns(a, axis=1))
        numpy.testing.assert_array_equal(ans0, tb.unique_columns(a, axis=0))

    def test_poisson_fit(self):
        """Make sure that we get the right Poisson fit answer"""
        numpy.random.seed(8675309)
        ans = 20
        data = poisson.rvs(ans, size=1000)
        res = tb.poisson_fit(data)
        self.assertEqual(ans, numpy.round(res.x))

    def test_assemble_qindenton_daily(self):
        """Assemble OMNI data structure from Qin-Denton daily files"""
        dailydir = os.path.join(spacepy_testing.datadir, 'qindenton_daily')
        omnidata = tb._assemble_qindenton_daily(dailydir)
        self.assertEqual(
            ['ByIMF', 'Bz1', 'Bz2', 'Bz3', 'Bz4', 'Bz5', 'Bz6', 'BzIMF',
             'DOY', 'Dst', 'G1', 'G2', 'G3', 'Kp', 'Pdyn', 'Qbits',
             'RDT', 'UTC', 'W1', 'W2', 'W3', 'W4', 'W5', 'W6', 'akp3',
             'dens', 'velo'],
            sorted(omnidata.keys()))
        numpy.testing.assert_array_equal(
            [14,  16,  18,  17,  17,  12,  10,  11,  11,   4,   0,  -8, -13,
             -13, -12, -11,  -9,  -5,   2,   6,   9,   9,  10,   6,  -2,  -8,
             -11, -11, -12, -20, -27, -29, -26, -22, -17, -22, -25, -29, -33,
             -36, -41, -47, -47, -39, -35, -41, -42, -45],
            omnidata['Dst'])
        numpy.testing.assert_array_equal(
            2, omnidata['Qbits']['W6'])


class TBTimeFunctionTests(unittest.TestCase):
    def setUp(self):
        super(TBTimeFunctionTests, self).setUp()
        dt1 = datetime.datetime(2000, 11, 12)
        self.dt_a = [dt1 + datetime.timedelta(hours=val)
                     for val in range(100)]
        self.dt_b = [dt1 + datetime.timedelta(hours=val)
                     for val in range(-20, 20)]
        self.dt_b2 = [dt1 + datetime.timedelta(hours=val)
                     for val in range(-20, -2)]
        # random.sample(list(range(100)), 100)
        self.dt_a_shuf = [
            dt1 + datetime.timedelta(hours=val)
            for val in
            [86, 75, 53, 74, 35, 57, 63, 84, 82, 89, 45, 10, 41, 78, 14, 62, 98,
             80, 42, 24, 31,  2, 34, 85, 28, 47, 21, 81, 54,  7, 12, 18, 83,  5,
             9,  3, 15, 40, 69, 38, 97, 36, 70, 25, 66, 23, 59, 94, 99, 60,  1,
             61, 11, 90, 52, 30, 13, 64, 49, 77, 27,  6, 16,  4, 76, 58, 19, 22,
             39, 55, 87, 37, 95, 29, 33, 72, 32, 48, 50,  8, 96, 93, 44, 73, 26,
             71, 88, 51, 79, 17, 20, 92, 68, 65, 91, 46,  0, 67, 56, 43]]
        # random.sample(list(range(-20, 20)), 40)
        self.dt_b_shuf = [
            dt1 + datetime.timedelta(hours=val)
            for val in
            [  2,   4,  -4, -11,  15, -20,   9, -15,   1,   3, -19,  -3, -12,
             -16, -13,  18,  -5,  -9,  -1,  16,  19,  -2,   6,   0,  -8,  11,
             -14, -10,  13,  14,  17, -17,  12,  -6,  -7,   5,   7,   8, -18,
             10]]

    def tearDown(self):
        super(TBTimeFunctionTests, self).tearDown()

    def test_tOverlap(self):
        """tOverlap should return a known value for known input"""
        real_ans = ([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
                     11, 12, 13, 14, 15, 16, 17, 18, 19],
                    [20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                     30, 31, 32, 33, 34, 35, 36, 37, 38, 39])
        ans = tb.tOverlap(self.dt_a, self.dt_b)
        self.assertEqual(real_ans, ans)
        self.assertEqual( (None, None), tb.tOverlap(self.dt_a, self.dt_b2) )

    def test_tOverlap_random(self):
        """Shuffle input before calling tOverlap"""
        real_ans = ([[11, 14, 21, 29, 30, 31, 33, 34, 35, 36, 50, 52,
                      56, 61, 62, 63, 66, 79, 89, 96],
                     [ 0,  1,  4,  6,  8,  9, 15, 19, 20, 22, 23, 25,
                       28, 29, 30, 32, 35, 36, 37, 39]])
        ans = tb.tOverlap(self.dt_a_shuf, self.dt_b_shuf)
        numpy.testing.assert_array_equal(real_ans, ans)

    def test_tOverlapHalf(self):
        """Get overlap of only one list"""
        real_ans = [20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                    30, 31, 32, 33, 34, 35, 36, 37, 38, 39]
        ans = tb.tOverlapHalf(self.dt_a, self.dt_b)
        self.assertEqual(real_ans, ans)

    def test_tOverlapHalf_random(self):
        """Shuffle input before calling tOverlapHalf"""
        real_ans = ([0, 1, 4, 6, 8, 9, 15, 19, 20, 22, 23, 25, 28,
                    29, 30, 32, 35, 36, 37, 39])
        ans = tb.tOverlapHalf(self.dt_a_shuf, self.dt_b_shuf)
        self.assertEqual(real_ans, ans)

    def test_tOverlapSorted(self):
        """Exploit the sorting for a fast tOverlap"""
        real_ans = ([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
                     11, 12, 13, 14, 15, 16, 17, 18, 19],
                    [20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                     30, 31, 32, 33, 34, 35, 36, 37, 38, 39])
        ans = tb.tOverlap(self.dt_a, self.dt_b, presort=True)
        numpy.testing.assert_array_equal(real_ans, ans)

    def test_tOverlapHalfSorted(self):
        """Get overlap of only one list, exploiting the sort"""
        real_ans = [20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
                    30, 31, 32, 33, 34, 35, 36, 37, 38, 39]
        ans = tb.tOverlapHalf(self.dt_a, self.dt_b, presort=True)
        numpy.testing.assert_array_equal(real_ans, ans)

    def test_tCommon(self):
        """tCommon should return a known value for known input"""
        real_ans = (array([ True,  True,  True,  True,  True,  True,  True,  True,  True,
                            True,  True,  True,  True,  True,  True,  True,  True,  True,
                            True,  True, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False,
                            False, False, False, False, False, False, False, False, False, False], dtype=bool),
                    array([False, False, False, False, False, False, False, False, False,
                           False, False, False, False, False, False, False, False, False,
                           False, False,  True,  True,  True,  True,  True,  True,  True,
                           True,  True,  True,  True,  True,  True,  True,  True,  True,
                           True,  True,  True,  True], dtype=bool))
        ans = tb.tCommon(self.dt_a, self.dt_b)
        self.assertEqual(real_ans[0].tolist(), ans[0].tolist())
        self.assertEqual(real_ans[1].tolist(), ans[1].tolist())
        real_ans2 = ([datetime.datetime(2000, 11, 12, 0, 0),
            datetime.datetime(2000, 11, 12, 1, 0, ),
            datetime.datetime(2000, 11, 12, 2, 0, ),
            datetime.datetime(2000, 11, 12, 3, 0, ),
            datetime.datetime(2000, 11, 12, 4, 0, ),
            datetime.datetime(2000, 11, 12, 5, 0, ),
            datetime.datetime(2000, 11, 12, 6, 0, ),
            datetime.datetime(2000, 11, 12, 7, 0, ),
            datetime.datetime(2000, 11, 12, 8, 0, ),
            datetime.datetime(2000, 11, 12, 9, 0, ),
            datetime.datetime(2000, 11, 12, 10, 0, ),
            datetime.datetime(2000, 11, 12, 11, 0, ),
            datetime.datetime(2000, 11, 12, 12, 0, ),
            datetime.datetime(2000, 11, 12, 13, 0, ),
            datetime.datetime(2000, 11, 12, 14, 0, ),
            datetime.datetime(2000, 11, 12, 15, 0, ),
            datetime.datetime(2000, 11, 12, 16, 0, ),
            datetime.datetime(2000, 11, 12, 17, 0, ),
            datetime.datetime(2000, 11, 12, 18, 0, ),
            datetime.datetime(2000, 11, 12, 19, 0, )],
           [datetime.datetime(2000, 11, 12, 0, 0, ),
            datetime.datetime(2000, 11, 12, 1, 0, ),
            datetime.datetime(2000, 11, 12, 2, 0, ),
            datetime.datetime(2000, 11, 12, 3, 0, ),
            datetime.datetime(2000, 11, 12, 4, 0, ),
            datetime.datetime(2000, 11, 12, 5, 0, ),
            datetime.datetime(2000, 11, 12, 6, 0, ),
            datetime.datetime(2000, 11, 12, 7, 0, ),
            datetime.datetime(2000, 11, 12, 8, 0, ),
            datetime.datetime(2000, 11, 12, 9, 0, ),
            datetime.datetime(2000, 11, 12, 10, 0, ),
            datetime.datetime(2000, 11, 12, 11, 0, ),
            datetime.datetime(2000, 11, 12, 12, 0, ),
            datetime.datetime(2000, 11, 12, 13, 0, ),
            datetime.datetime(2000, 11, 12, 14, 0, ),
            datetime.datetime(2000, 11, 12, 15, 0, ),
            datetime.datetime(2000, 11, 12, 16, 0, ),
            datetime.datetime(2000, 11, 12, 17, 0, ),
            datetime.datetime(2000, 11, 12, 18, 0, ),
            datetime.datetime(2000, 11, 12, 19, 0, )])
        ans = tb.tCommon(self.dt_a, self.dt_b, mask_only=False)
        self.assertEqual(real_ans2[0], ans[0])
        self.assertEqual(real_ans2[1], ans[1])
        # test ts1 being an array
        ans = tb.tCommon(array(self.dt_a), self.dt_b, mask_only=False)
        numpy.testing.assert_equal(real_ans2[0], ans[0])
        numpy.testing.assert_equal(real_ans2[1], ans[1])
        # test ts2 being an array
        ans = tb.tCommon(self.dt_a, array(self.dt_b), mask_only=False)
        numpy.testing.assert_equal(real_ans2[0], ans[0])
        numpy.testing.assert_equal(real_ans2[1], ans[1])

    def test_eventTimer(self):
        """eventTimer should behave in a known way"""
        realstdout = sys.stdout
        output = io.StringIO()
        sys.stdout = output
        t1 = time.time()
        time.sleep(0.25)
        t2 = tb.eventTimer('', t1)
        sys.stdout = realstdout
        result = output.getvalue()
        output.close()
        #There may be some overhead that pushes this past 0.25, but should
        #never be less
        self.assertTrue(0.25 <= t2 - t1 < 0.28)
        m = re.match(r"^\('(\d\.\d\d)', ''\)\n$", result)
        self.assertTrue(m)
        self.assertTrue(0.25 <= float(m.group(1)) < 0.28)

    def test_windowMean_outputTimes(self):
        '''windowMean should return a known set of output times for a given set of input times and windows'''
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(hours=1)
            olap = datetime.timedelta(0)
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(minutes=n*15) for n in range(48)]
            #last time is datetime.datetime(2001, 1, 1, 11, 45), so last hourly bin should
            #cover 1100 to 1200 and be centered at 1130
            data= [10]*48
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1))
            od_ans = [10]*12
            ot_ans = [datetime.datetime(2001, 1, 1, 0, 30),
                      datetime.datetime(2001, 1, 1, 1, 30),
                      datetime.datetime(2001, 1, 1, 2, 30),
                      datetime.datetime(2001, 1, 1, 3, 30),
                      datetime.datetime(2001, 1, 1, 4, 30),
                      datetime.datetime(2001, 1, 1, 5, 30),
                      datetime.datetime(2001, 1, 1, 6, 30),
                      datetime.datetime(2001, 1, 1, 7, 30),
                      datetime.datetime(2001, 1, 1, 8, 30),
                      datetime.datetime(2001, 1, 1, 9, 30),
                      datetime.datetime(2001, 1, 1, 10, 30),
                      datetime.datetime(2001, 1, 1, 11, 30)]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMean1(self):
        """windowMean should give known results 1(regression)"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1))
            od_ans = [15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0]
            ot_ans = [datetime.datetime(2001, 1, 1, 12, 0),
                      datetime.datetime(2001, 1, 2, 0, 0),
                      datetime.datetime(2001, 1, 2, 12, 0),
                      datetime.datetime(2001, 1, 3, 0, 0),
                      datetime.datetime(2001, 1, 3, 12, 0),
                      datetime.datetime(2001, 1, 4, 0, 0),
                      datetime.datetime(2001, 1, 4, 12, 0),
                      datetime.datetime(2001, 1, 5, 0, 0),
                      datetime.datetime(2001, 1, 5, 12, 0),
                      ]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMean2(self):
        """windowMean should give known results 2(regression)"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap)
            od_ans = [15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0]
            ot_ans = [datetime.datetime(2001, 1, 1, 12, 30),
                      datetime.datetime(2001, 1, 2, 0, 30),
                      datetime.datetime(2001, 1, 2, 12, 30),
                      datetime.datetime(2001, 1, 3, 0, 30),
                      datetime.datetime(2001, 1, 3, 12, 30),
                      datetime.datetime(2001, 1, 4, 0, 30),
                      datetime.datetime(2001, 1, 4, 12, 30),
                      datetime.datetime(2001, 1, 5, 0, 30),
                      datetime.datetime(2001, 1, 5, 12, 30)]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMean3(self):
        """windowMean should give known results 3(regression)"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            time[50:] = [val + datetime.timedelta(days=2) for val in time[50:]]
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1))
            od_ans = [ 15.,  15.,  15.,  15.,  15.,  numpy.nan,  numpy.nan,  15.,  15.,  15.,  15., 15., 15.]
            ot_ans = [datetime.datetime(2001, 1, 1, 12, 0),
                      datetime.datetime(2001, 1, 2, 0, 0),
                      datetime.datetime(2001, 1, 2, 12, 0),
                      datetime.datetime(2001, 1, 3, 0, 0),
                      datetime.datetime(2001, 1, 3, 12, 0),
                      datetime.datetime(2001, 1, 4, 0, 0),
                      datetime.datetime(2001, 1, 4, 12, 0),
                      datetime.datetime(2001, 1, 5, 0, 0),
                      datetime.datetime(2001, 1, 5, 12, 0),
                      datetime.datetime(2001, 1, 6, 0, 0),
                      datetime.datetime(2001, 1, 6, 12, 0),
                      datetime.datetime(2001, 1, 7, 0, 0),
                      datetime.datetime(2001, 1, 7, 12, 0),
                      ]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMean4(self):
        """windowMean should give known results 4(regression)"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            time[50:] = [val + datetime.timedelta(days=2) for val in time[50:]]
            # now test the pointwise
            outdata, outtime = tb.windowMean(data, winsize=24, overlap=12)
            od_ans = [15.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0]
            ot_ans = [12.0, 24.0, 36.0, 48.0, 60.0, 72.0, 84.0]
            numpy.testing.assert_almost_equal(ot_ans, outtime)
            numpy.testing.assert_almost_equal(od_ans, outdata)

    def test_windowMean5(self):
        """windowMean should give known results 5(regression)"""
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore', r'windowmean\:', UserWarning)
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            time[50:] = [val + datetime.timedelta(days=2) for val in time[50:]]
            # winsize tests
            outdata, outtime = tb.windowMean(data, winsize=24.6, overlap=12)
            od_ans, ot_ans = tb.windowMean(data, winsize=24.6, overlap=12)
            numpy.testing.assert_almost_equal(ot_ans, outtime)
            numpy.testing.assert_almost_equal(od_ans, outdata)
            outdata, outtime = tb.windowMean(data, winsize=0.4)
            od_ans, ot_ans = tb.windowMean(data, winsize=1.0)
            numpy.testing.assert_almost_equal(ot_ans, outtime)
            numpy.testing.assert_almost_equal(od_ans, outdata)
            outdata, outtime = tb.windowMean(data, winsize=1.0, overlap=2)
            od_ans, ot_ans = tb.windowMean(data, winsize=1.0, overlap=0)
            numpy.testing.assert_almost_equal(ot_ans, outtime)
            numpy.testing.assert_almost_equal(od_ans, outdata)

    def test_windowMean_op(self):
        """windowMean should give known results (regression)"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(hours=12)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1), op=len)
            od_ans = [24, 24, 24, 24, 24, 24, 24, 16, 4]
            ot_ans = [datetime.datetime(2001, 1, 1, 12, 0),
                      datetime.datetime(2001, 1, 2, 0, 0),
                      datetime.datetime(2001, 1, 2, 12, 0),
                      datetime.datetime(2001, 1, 3, 0, 0),
                      datetime.datetime(2001, 1, 3, 12, 0),
                      datetime.datetime(2001, 1, 4, 0, 0),
                      datetime.datetime(2001, 1, 4, 12, 0),
                      datetime.datetime(2001, 1, 5, 0, 0),
                      datetime.datetime(2001, 1, 5, 12, 0)]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMean_op2(self):
        """windowMean should give expected sums with len as passed function"""
        with warnings.catch_warnings():
            warnings.simplefilter('always')
            wsize = datetime.timedelta(days=1)
            olap = datetime.timedelta(0)
            data = [10, 20]*50
            time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
            #four points lie on the 5th, so the sum for that day is 4
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1), op=len)
            od_ans = [24, 24, 24, 24, 4]
            ot_ans = [datetime.datetime(2001, 1, 1, 12, 0),
                      datetime.datetime(2001, 1, 2, 12, 0),
                      datetime.datetime(2001, 1, 3, 12, 0),
                      datetime.datetime(2001, 1, 4, 12, 0),
                      datetime.datetime(2001, 1, 5, 12, 0)]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_windowMeanInputs(self):
        """windowMean does some input checking (regression)"""
        wsize = datetime.timedelta(days=1)
        olap = datetime.timedelta(hours=12)
        data = [10, 20]*50
        time = [datetime.datetime(2001,1,1) + datetime.timedelta(hours=n, minutes = 30) for n in range(100)]
        self.assertRaises(ValueError, tb.windowMean, data[1:], time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1))
        self.assertRaises(TypeError, tb.windowMean, data, time, winsize='bad', overlap=olap, st_time=datetime.datetime(2001,1,1))
        self.assertRaises(TypeError, tb.windowMean, data, time, winsize=wsize, overlap='bad', st_time=datetime.datetime(2001,1,1))
        self.assertRaises(TypeError, tb.windowMean, data, time, overlap=olap, st_time=datetime.datetime(2001,1,1))
        olap = datetime.timedelta(days=2)
        self.assertRaises(ValueError, tb.windowMean, data, time, winsize=wsize, overlap=olap, st_time=datetime.datetime(2001,1,1))
        time = list(range(len(time)))
        self.assertRaises(TypeError, tb.windowMean, data, time, overlap=olap, st_time=datetime.datetime(2001,1,1))

    def test_windowMean_2d(self):
        """windowMean flattens and extends the time var over all the other dims"""
        wsize = 2
        olap = 0
        data = numpy.arange(20).reshape(10,2)
        out = tb.windowMean(data, winsize=wsize, overlap=olap)
        ansd = [  1.5,   5.5,   9.5,  13.5]
        numpy.testing.assert_almost_equal(ansd, out[0])
        anst = [ 1.,  3.,  5.,  7.]
        numpy.testing.assert_almost_equal(anst, out[1])

    def test_windowMeanNotDatetime(self):
        """windowMean should give known results, with non-datetime time"""
        with warnings.catch_warnings():
            warnings.filterwarnings(
                'ignore', r'windowmean\:', UserWarning)
            # same setup as windowMean3, but 'time' is in fractional days
            wsize = 1.
            olap = .5
            data = [10, 20] * 50
            time = [(n + .5) / 24 for n in range(100)]
            time[50:] = [val + 2 for val in time[50:]]
            outdata, outtime = tb.windowMean(data, time, winsize=wsize, overlap=olap, st_time=0.)
            od_ans = [ 15.,  15.,  15.,  15.,  15.,  numpy.nan,  numpy.nan,  15.,  15.,  15.,  15., 15., 15.]
            ot_ans = [.5 * n for n in range(1, 14)]
            numpy.testing.assert_almost_equal(od_ans, outdata)
            self.assertEqual(ot_ans, outtime)

    def test_link_extracter(self):
        """Get links from sample html"""
        indata = """
<!DOCTYPE html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <title>SpacePy 0.6.0 documentation &#8212; SpacePy v0.6.0 Manual</title>
  </head><body>
  <section id="spacepy-version-documentation">
<h1>SpacePy 0.6.0 documentation<a class="headerlink" href="#spacepy-version-documentation" title="Permalink to this heading"></a></h1>
<dl class="simple">
<dt>To cite the code itself:</dt><dd><p>&#64;software{spacepy_code,
doi          = {10.5281/zenodo.3252523},
url          = {<a class="reference external" href="https://doi.org/10.5281/zenodo.3252523">https://doi.org/10.5281/zenodo.3252523</a>}
}</p></dd></dl>
</section></body></html>
        """
        p = tb.LinkExtracter()
        p.feed(indata)
        p.close()
        self.assertEqual(
            ['#spacepy-version-documentation', 'https://doi.org/10.5281/zenodo'
             '.3252523'], p.links)


class ArrayBinTests(unittest.TestCase):
    """Tests for arraybin function"""

    def testNormalList(self):
        """Non-pathological cases, lists as input"""
        inputs = [[list(range(10)), [4.2]],
                  [[5, 6, 7, 8, 9, 10, 11, 12], [7, 11]],
                  [[5, 6, 7, 8, 9, 10, 11, 12], [7, 11, 11.5, 13]],
                  ]
        outputs = [[[0, 1, 2, 3, 4], [5, 6, 7, 8, 9]],
                   [[0, 1], [2, 3, 4, 5], [6, 7]],
                   [[0, 1], [2, 3, 4, 5], [6], [7], []],
                    ]
        for (input, output) in zip(inputs, outputs):
            self.assertEqual(output,
                             tb.arraybin(*input))

class TBPlotTests(spacepy_testing.TestPlot):
    """Toolbox tests that make plots"""

    def testBootHistoPlot(self):
        """Bootstrap histogram makes a plot"""
        numpy.random.seed(28420)
        data = numpy.random.randn(1000)
        bin_edges, ci_low, ci_high, sample, bars = spacepy.toolbox.bootHisto(
            data, n=1000, seed=28420, plot=True)
        # Return values checked in testBootHisto, checking plot only.
        self.assertEqual(10, len(bars))  # len(bin_edges) - 1
        self.assertEqual(7, bars[0].get_height())  # sample[0]
        self.assertAlmostEqual(0.766784192,  # bin_edges[1] - bin_edges[0]
                               bars[0].get_width())
        self.assertAlmostEqual(-3.173718043,  # bin_edges[0]
                               bars[0].get_x())
        self.assertEqual(10, len(bars.errorbar[2][0].get_segments()))


class UpdateTests(unittest.TestCase):
    """Tests for update, _crawl_yearly, and _get_cdaweb_omni2"""

    def _make_mock_get_url(self, cached_calls):
        base_html = b'<a href="2024/">2024/</a>'
        year_html = b'<a href="omni2_h0_mrg1hr_20240101_v01.cdf">file</a>'

        def fake_get_url(url, outfile=None, reporthook=None, cached=False,
                         keepalive=False, conn=None):
            if outfile is None:
                data = year_html if url.endswith('/2024/') else base_html
                return (data, conn) if keepalive else data
            cached_calls.append(cached)
            if cached and os.path.exists(outfile):
                return (None, conn) if keepalive else None
            with open(outfile, 'wb') as f:
                f.write(b'cdf')
            return (b'cdf', conn) if keepalive else b'cdf'

        return fake_get_url

    def test_crawl_yearly_cached_and_return_unchanged(self):
        """_crawl_yearly returns filenames when return_unchanged=True"""
        td = tempfile.mkdtemp()
        try:
            cdf_path = os.path.join(td, 'omni2_h0_mrg1hr_20240101_v01.cdf')
            with open(cdf_path, 'wb') as f:
                f.write(b'cdf')
            cached_calls = []
            fake_get_url = self._make_mock_get_url(cached_calls)
            with mock.patch.object(tb, 'get_url', side_effect=fake_get_url), \
                    mock.patch.dict(spacepy.config, {'keepalive': False}):
                res_cached = tb._crawl_yearly(
                    'https://example.invalid/omni2/',
                    r'omni2_h0_mrg1hr_\d{8}_v\d+\.cdf',
                    td, name='OMNI2', cached=True)
                self.assertIsNone(res_cached)
                res_forced = tb._crawl_yearly(
                    'https://example.invalid/omni2/',
                    r'omni2_h0_mrg1hr_\d{8}_v\d+\.cdf',
                    td, name='OMNI2', cached=True, return_unchanged=True)
                self.assertEqual(
                    ['omni2_h0_mrg1hr_20240101_v01.cdf'], res_forced)
                self.assertEqual([True, True], cached_calls)
        finally:
            shutil.rmtree(td)

    def test_update_omni2_regenerates_hdf5_and_passes_cached(self):
        """update(omni2=True) rebuilds missing HDF5 and passes cached arg"""
        import spacepy.datamodel as dm

        td = tempfile.mkdtemp()
        try:
            datadir = os.path.join(td, 'data')
            cdfs_dir = os.path.join(datadir, 'omni2cdfs')
            os.makedirs(cdfs_dir)
            cdf_file = os.path.join(
                cdfs_dir, 'omni2_h0_mrg1hr_20240101_v01.cdf')
            with open(cdf_file, 'wb') as f:
                f.write(b'cdf')
            h5_file = os.path.join(datadir, 'omni2data.h5')

            all_cdf_keys = [
                'ABS_B', 'AE', 'AL_INDEX', 'AP_INDEX', 'AU_INDEX', 'BX_GSE',
                'BY_GSE', 'BZ_GSE', 'BY_GSM', 'BZ_GSM', 'Beta', 'Day', 'DST',
                'E', 'F', 'F10_INDEX', 'HR', 'IMF', 'IMF_PTS', 'KP',
                'Mach_num', 'MFLX', 'Mgs_mach_num', 'N', 'PC_N_INDEX', 'PHI-V',
                'PHI_AV', 'PLS', 'PLS_PTS', 'PR-FLX_1', 'PR-FLX_10',
                'PR-FLX_2', 'PR-FLX_30', 'PR-FLX_4', 'PR-FLX_60', 'Pressure',
                'R', 'Ratio', 'Rot#', 'SIGMA-ABS_B', 'SIGMA-B', 'SIGMA-Bx',
                'SIGMA-By', 'SIGMA-Bz', 'SIGMA-N', 'SIGMA-PHI-V', 'SIGMA-T',
                'SIGMA-THETA-V', 'SIGMA-V', 'SIGMA-ratio',
                'Solar_Lyman_alpha', 'T', 'THETA-V', 'THETA_AV', 'V', 'YR',
            ]

            def fake_concat(_cdfs):
                sd = dm.SpaceData()
                sd['Epoch'] = dm.dmarray(
                    [datetime.datetime(2024, 1, 1, 0, 0)], dtype=object)
                for k in all_cdf_keys:
                    sd[k] = dm.dmarray([1.0], dtype=numpy.float32)
                return sd

            fake_istp = types.SimpleNamespace(nanfill=lambda v: None)
            fake_pycdf = types.SimpleNamespace(
                CDF=lambda p: p,
                concatCDF=fake_concat,
                istp=fake_istp,
            )

            cached_calls = []
            fake_get_url = self._make_mock_get_url(cached_calls)
            to_hdf5_calls = []

            def fake_to_hdf5(fname, data):
                to_hdf5_calls.append(fname)
                with open(fname, 'wb') as f:
                    f.write(b'h5')

            with mock.patch.object(spacepy, 'DOT_FLN', td), \
                    mock.patch.dict(
                        spacepy.config,
                        {'omni2_url': 'https://example.invalid/omni2/',
                         'keepalive': False}), \
                    mock.patch.object(tb, 'get_url', side_effect=fake_get_url), \
                    mock.patch.object(dm, 'toHDF5', side_effect=fake_to_hdf5), \
                    mock.patch.object(
                        spacepy, 'pycdf', fake_pycdf, create=True), \
                    mock.patch.dict(
                        sys.modules,
                        {'spacepy.pycdf': fake_pycdf,
                         'spacepy.pycdf.istp': fake_istp}):
                # Missing HDF5 must be built even when cached CDF is unchanged
                tb.update(omni2=True, cached=True)
                self.assertTrue(os.path.exists(h5_file))
                self.assertEqual([h5_file], to_hdf5_calls)
                self.assertEqual([True], cached_calls)

                # Existing HDF5 with unchanged cached CDF skips rebuild
                tb.update(omni2=True, cached=True)
                self.assertEqual(1, len(to_hdf5_calls))
                self.assertEqual([True, True], cached_calls)

                # cached=False must be passed through and rebuild HDF5
                tb.update(omni2=True, cached=False)
                self.assertEqual(2, len(to_hdf5_calls))
                self.assertEqual([True, True, False], cached_calls)
        finally:
            shutil.rmtree(td)


if __name__ == "__main__":
    unittest.main()
