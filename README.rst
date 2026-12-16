
PeleAnalysis
============

This repository contains a collection of standalone routines for processing plotfiles created with the AMReX software framework for block-structured adaptive mesh refinement simulations.  Documentation is under development, but is
available at ::

   https://peleanalysis.readthedocs.io/en/latest/

AMReX is required for these tools, and is available https://github.com/AMReX-Codes/amrex

Building
--------

AMReX and PelePhysics come in as git submodules, so no separate checkout is needed ::

    git clone --recursive https://github.com/AMReX-Combustion/PeleAnalysis.git
    cd PeleAnalysis/Src
    make -j8 EBASE=grad DIM=3

``EBASE`` names the tool, i.e. the ``.cpp`` file in ``Src`` without its extension.  The
usual AMReX options apply on the command line: ``DIM`` (2 or 3), ``COMP``, ``USE_MPI``,
``USE_OMP`` and ``DEBUG``.  Companion Fortran kernels and extra AMReX components are
added by ``Src/GNUmakefile`` automatically.  ``decimateMEF`` needs qslim built first
(``make qslim EBASE=decimateMEF``, which needs the OpenGL headers), and ``convert2hdf5``
needs HDF5 with the ZFP filter.

To build every tool and report any that fail, as CI does ::

    Tools/buildAllTools.sh

The AMRComplex tools have their own makefile, ``Src/GNUmakefile.AMRComplex``, and their
own build-and-verify script, ``Tools/amrBuildAndTest.sh``; see ``Src/README.md``.

Contributions
-------------

To add a new feature to PeleAnalysis, the procedure is:

1. Create a branch for the new feature (locally) ::

    git checkout -b AmazingNewFeature

2. Develop the feature, merging changes often from the `development` branch into your AmazingNewFeature branch ::
   
    git commit -m "Developed AmazingNewFeature"
    git checkout development
    git pull                     [fix any identified conflicts between local and remote branches of "development"]
    git checkout AmazingNewFeature
    git merge development        [fix any identified conflicts between "development" and "AmazingNewFeature"]

3. Push feature branch to PeleAnalysis repository (if you have write access, otherwise fork the repo and
push the new branch to your fork)::

    git push -u origin AmazingNewFeature [Note: -u option required only for the first push of new branch]

4.  Submit a merge request through the github project page - be sure you are requesting to merge your branch to the development branch.




Documentation
-------------
Documentation for the analysis routines exists in the Docs directory. To build the documentation::

    cd Docs
    make html


Acknowledgment
--------------
This research was supported by the Exascale Computing Project (ECP), Project
Number: 17-SC-20-SC, a collaborative effort of two DOE organizations -- the
Office of Science and the National Nuclear Security Administration --
responsible for the planning and preparation of a capable exascale ecosystem --
including software, applications, hardware, advanced system engineering, and
early testbed platforms -- to support the nation's exascale computing
imperative.
