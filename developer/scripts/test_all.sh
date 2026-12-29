#!/usr/bin/env bash

# Test lots of python/dependency versions.
# Basically superfluous to the CI, but nice to be able to test easily without
# having to put in the PR....

# This might be necessary for some versions of scipy that don't have binaries
sudo aptitude install libblas-dev liblapack-dev
# download/install miniconda
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash ./Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda
# download/install CDF
wget https://spdf.gsfc.nasa.gov/pub/software/cdf/dist/cdf39_2/linux/cdf39_2-dist-cdf.tar.gz; tar xzf cdf39_2-dist-cdf.tar.gz; pushd cdf39_2-dist-main; make OS=linux ENV=gnu -f Makefile-classic all; make INSTALLDIR=$HOME/cdf -f Makefile-classic install; popd
source ${HOME}/cdf/bin/definitions.B

# For the most part, these versions are: what's the earliest we support,
# coupled with what's the earliest and latest version of each dep
# which works with that Python.
TESTS=(
       "3.7|pip~=20.0.0 setuptools~=44.1.0 wheel~=0.34.2 cython<3.0|numpy>=1.15.1,<1.16.0|python-dateutil~=2.5.0 scipy>=1.0.0,<1.1.0 matplotlib~=3.1.0 h5py~=2.10.0 astropy>=2.0,<2.1 pandas~=0.23.0|old"
       "3.7|pip setuptools wheel cython|numpy>=1.21.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.8|pip~=20.0.0 setuptools~=44.1.0 wheel~=0.34.2 cython<3.0|numpy~=1.18.0|python-dateutil~=2.5.0 scipy~=1.1.0 matplotlib~=3.1.0 h5py~=2.10.0 astropy>=2.0,<2.1 pandas~=0.24.0|old"
       "3.8|pip setuptools wheel cython|numpy>=1.21.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.9|pip~=20.0.0 setuptools~=44.1.0 wheel~=0.34.2 cython<3.0|numpy>=1.18.0,<1.19.0|python-dateutil~=2.6.1 scipy>=1.5.0,<1.6.0 matplotlib~=3.1.0 h5py~=2.10.0 astropy>=2.0,<2.1 pandas~=0.25.0|old"
       "3.9|pip setuptools wheel|numpy>=1.21.0 cython|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.10|pip~=20.0.0 setuptools~=44.1.0 wheel~=0.34.2 cython<3.0|numpy>=1.21.0,<1.22.0|python-dateutil~=2.7.0 scipy>=1.7.2,<1.8.0 matplotlib~=3.1.0 h5py>=3.6,<3.7 astropy>=4.0,<4.1 pandas~=1.2.0|old"
       "3.10|pip setuptools wheel cython|numpy>=1.21.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.11|pip~=20.0.0 setuptools~=44.1.0 wheel~=0.34.2 cython<3.0|numpy~=1.23.0|python-dateutil~=2.8.1 scipy~=1.9.0 matplotlib~=3.1.0 h5py~=3.8.0 astropy~=5.0.0 pandas~=1.5.0|old"
       "3.11|pip setuptools wheel cython|numpy>=1.26.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.12|pip~=23.1.0 setuptools~=66.1.0 wheel~=0.34.2 cython<3.0|numpy~=1.24.0|python-dateutil~=2.8.1 scipy~=1.11.0 matplotlib~=3.5.0 h5py~=3.10.0 astropy~=5.3.0 pandas~=1.5.0|old"
       "3.12|pip setuptools wheel|numpy>=1.26.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.13|pip~=23.1.0 setuptools~=66.1.0 wheel~=0.34.2 cython~=3.0.0 pkgconfig|numpy~=2.1.0|python-dateutil~=2.8.1 scipy~=1.14.0 matplotlib~=3.6.0 h5py~=3.11.0 astropy~=6.1.0 pandas~=2.2.0|old"
       "3.13|pip setuptools wheel|numpy>=2.1.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.14|pip~=23.1.0 setuptools~=66.1.0 wheel~=0.34.2 cython~=3.0.0 pkgconfig|numpy~=2.3.0|python-dateutil~=2.8.1 scipy~=1.16.0 matplotlib~=3.10.0 h5py~=3.13.0 astropy~=7.1.0 pandas~=2.3.0|old"
       "3.14|pip setuptools wheel|numpy>=2.3.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
       "3.15|pip~=25.2.0 setuptools~=66.1.0 wheel~=0.34.2 cython~=3.0.0 pkgconfig|numpy~=2.5.0|python-dateutil~=2.8.1 scipy~=1.18.0 matplotlib~=3.11.0 h5py~=3.13.0 astropy~=7.2.0 pandas~=3.0.0|old"
       "3.15|pip setuptools wheel|numpy>=2.5.0|python-dateutil scipy matplotlib h5py astropy pandas|new"
      )
for thisTest in "${TESTS[@]}"
do
    IFS='|' read -ra tmpTest <<< "$thisTest"
    PYVER=${tmpTest[0]}
    PIP="${tmpTest[1]}"
    NUMPY="${tmpTest[2]}"
    PIPLIST="${tmpTest[3]}"
    DEPSTRAT="${tmpTest[4]}"
    ENVNAME=py${PYVER//.}
    ~/miniconda/bin/conda create -y -n ${ENVNAME} --channel conda-forge python=${PYVER}
    source ~/miniconda/bin/activate ${ENVNAME}
    # Get the preferred version of install tools, numpy's dependencies
    pip install --no-build-isolation ${PIP}
    # Get numpy in first (lots uses distutils)
    pip install --no-build-isolation ${NUMPY}
    # Don't let it grab a different version of numpy later,
    # and always build against the installed numpy
    if [ "$DEPSTRAT" = "old" -a \( ${PYVER} = "3.7" -o ${PYVER} = "3.8" \) ]; then
	# scipy < 1.5 doesn't build on gcc 10+ without this argument
	FOPT="-fallow-argument-mismatch" pip install --no-build-isolation ${NUMPY} ${PIPLIST}
    else
	pip install --no-build-isolation ${NUMPY} ${PIPLIST}
    fi
    rm -rf build
    # Make sure not building against user's version of libraries
    # pip install . does not cache the wheel (phew)
    PYTHONNOUSERSITE=1 PYTHONPATH= pip install --no-build-isolation --no-deps .
    pushd tests
    echo Python ${PYVER}
    echo ${NUMPY} ${PIPLIST}
    PYTHONNOUSERSITE=1 PYTHONPATH= python test_all.py
    popd
    conda deactivate
    ~/miniconda/bin/conda env remove --name ${ENVNAME}
done
rm -rf ~/miniconda
rm ./Miniconda3-latest-Linux-x86_64.sh
