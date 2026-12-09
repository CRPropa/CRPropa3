## CRPropa vNext

### Bug fixes:
* Double free error can now be prevented by handing over stack objects as reference to `ref_ptr<Obj>` instead as pointer
* Fixed solving issues when attempting to install `matplotlib==3.11.0`, `python==3.14.6`, and `crpropa==3.3` together 
* Fixed taskedSecondary parameter growing larger than number of scheduled secondaries
* Fixed HepPID rejecting dyon IDs whose electric charge is a multiple of 10 (which got charge 0); pure magnetic monopoles (4110000) are now accepted. (fixes issue [#597])

### New features:
* Velocities can now be smaller then light speed
* Added `getSpeed` function to `ParticleState` to get the scalar value of `getVelocity` directly
* Added `RelativisticLimit` and `setRelativisticLimit` so the limit at which particles should be handled non-relativistically can be set by the user
* Added `ObserverSpacialEvolution` that observes the Candidate at different lengths instead of times
* Added `MaximumTime` break condition that rejects the Candidate when a given time is reached
* Added `UF26Field`, the random Galactic magnetic field models expDisk and ringDisk of Unger & Farrar (arXiv:2608.21293), scaling a user-supplied turbulent field to the model's rms strength
* Added `double NuclearDecay::halfLife(int id, double gamma)` that returns the half life of the given particle id.
* Added new helper functions `ParticleState::setCharge` and `ParticleState::setMass`

### Interface changes:
* CRPropa now uses explicit time as steps instead of length steps
* Added `ObserverTimeSnapshot` which takes explicit times instead of lengths like the now deprecated `ObserverTimeEvolution`
* Added `ObserverSpacialEvolution` which behaves the same as old now deprecated `ObserverTimeEvolution`
* Added overloads to propagators that take time steps instead of length steps
* Length steps in propagator constructors are now directly converted to times by dividing by `c_light` to preserve old behaviour
* The energy stored in `ParticleState` is now explicitly only the kinetic energy

### Features that are deprecated and will be removed after this release
* Propagation constructors will only accept minimum and maximum times instead of length and will take them in the the same order it takes length steps now
* `ObserverTimeEvolution` will be removed, use `ObserverSpacialEvolution` for the same behaviour

### Removed features
* Removed unused particle ID translators from `libs/HepPID`.
* Removed `Clock.h` (can be replaced with `std::chrono::high_resolution_clock` from `chrono.h`)
* Removed `AssocVector.h` (can be replaced with `std::unordered_map` from `unordered_map.h`)
* Removed `initHelicalTurbulence`, `turbulentCorrelationLength` and `initTurbulence` since they are deprecated since 3.1.7
* Removed `PhotonOutput1D` since it is deprecated since 3.1.5

### New plugins and resources linked on the webpages
* Pybind11 python bindings as an alternative to the default swig bindings


## CRPropa 3.3

### Bug fixes:
* Fixed the secondariesFirst parameter not actually allowing secondary particles to be propagated before the primary 
* Threshold calculation in PhotoPionProduction
* Bug fixed when generating python binding for variants with some specific compilers (e.g., clang-llvm 21).

### New features:

* Improved plugin-template and added test to ensure the template is working
* Added position-dependent photon fields
* Secondaries are now distributed over multiple threads if OpenMP parallelisation is enabled
* Advanced CMake finder for CRPropa, to be used with plugins.
* Exposed `getRate` function for electromagnetic interactions


### Interface changes:

### Features that are deprecated and will be removed after this release

### Removed features

* Galactic Magnetic Lenses and connected external libraries (HealpixBase, Eigen)

### New plugins and resources linked on the webpages
* Spatial grids for ISRF photon field 


## CRPropa 3.2.2

### Bug fixes:

* Fixed sign for exponential decay of magn. field strength with Galactic height in LogarithmicSpiralField
* Fixed r term in source distribution for SNR and Pulsar
* Fixed wrong mass inheritance for secondaries other than nuclei or electron/positron
* Fixed wrong generation of interval ranges in ObserverTimeEvolution
* Fixed several compile warnings, e.g., in sophia_interface.f
* Fixed broken doxygen commands
* Fixed Bphi component for r<=r1 in CMZField
* Fixed several issues in Variant and Random
* Fixed setExtends in PeriodicMagneticField
* Fixed constantScaleBendover which was not initialized
* Fixed issue when including CRPropa as a subproject by making all paths realtive to the current source and binary directory

### New features:

* Added new backwards-compatible function particleMass that returns particle mass also for non-nuclei
* Added the new Galactic magnetic field models from Unger&Farrar arXiv:2311.12120
* Added EBL model from Finke et al. 2022
* Added ReflectiveShell boundary condition
* Added overridable getTime function to ObserverTimeEvolution which is called instead of detList.
  Old functionalities are preserved by adding old functions and setter/getter functions.
* Added advanced cmake variable `CRPROPA_EXTRA_INCLUDES` that can be used to also get the normally
  hidden include folders


### Interface changes:

* The next CRPropa relase will likely require support for the CXX 23 standard

### Features that are deprecated and will be removed after this release

* Galactic Magnetic Lenses

### Removed features

* AMRMagneticField - underlying library (saga) is no longer supported.
* ObserverPoint: Use Observer1D instead.

### New plugins and resources linked on the webpages


## CRPropa 3.2.1

### Bug fixes:

* Re-added ToroidalHaloField and LogarithmicSpiralField models. Note, that the class name was also corrected in spelling: TorroidalHaloField --> ToroidalHaloField
* Synchronized signature of ParticleSplitting constructor

### New features:

* New candidate property tagOrigin to trace back which source or which interaction created the candidate
* New interface for massdistributions given on a Grid1f
* Grids can be restricted to the volume without repetition (clipVolume parameter)
* SourceFeature to sample the source position from a given massdistribution
* EBL model from Saldana-Lopez et al. 2021
* New module CandidateSplitting for better statistics at high energies for e.g. diffusive shock acceleration
* New advection fields for modeling diffusive shock acceleration at 1D planar, oblique and spherical shocks

### Interface changes:

* Weight column in hdf-Output is now called "W", which is the same as for TextOutput.

### Features that are deprecated and will be removed after this release

* ObserverPoint will be renamed into Observer1D.
* AMRMagneticField - underlying library (saga) is no longer supported.

### Removed features

* External extensions DINT and Eleca, which can be replaced with the
  EM*-modules combined with the thinning option for reasonable computation
  times.

### New plugins and resources linked on the webpages:

* FieldlineIntegrator
* grplinst
* monopole
* ROOTOutputPlugin


## CRPropa 3.2

### Bug fixes:

* Fix of reflective boundary condition for scalar- and vectorgrids
  that showed asymmetry and discontinuities (See issue [#361]).
* Fix in EMTripletPairProduction
* Fix of the data files of the Hackstein EGMF models as well as the
  corresponding example notebook.
* Fix of axis normalization of getRotated in Vector3.h.
* Fix of secondary spectra in electromagnetic interactions
  (EM*-modules), issue [#334] and pull request [#15] in crpropa-data.
* Fix weight inheritance for secondary particles; they are created with
  their parents weights as intial weights now.

### New features:

* Add modules for first and second order Fermi acceleration
* Make custom photon fields available in the PhotoPionProduction module.
* Add tricubic- and nearest neighbour interpolation routines for scalar-
  and vectorgrids.
* Add the new PolarizedSingleModeMagneticField class for polarized/
  helical single mode magnetic field models.
* Add a source feature for targeted emission, following the
  von-Mises-Fisher distribution
* Updates in SNR and pulsar source distributions

### Interface changes:

* Plane wave and grid turbulence models use same parameter convention now

### Features that are deprecated and will be removed after this release

* External extensions DINT and Eleca, which can be replaced with the
  EM*-modules combined with the thinning option for reasonable computation
  times.

### New plugins and resources linked on the webpages:

* Updated version of the CLUES EGMF models


## CRPropa 3.1.7

### Bug fixes:

* Re-add URB that was temporarily not available in the (unreleased) master branch.
* Turbulent fields generated on a grid were limited up to 2048 grid-size due to
  an integer overflow (i.e. 2048^3 index > signed int); solved by replacing
  int with size_t

### New features:

* New model for the radio background added: Nitu et al. 2021 measurements.
* New model for the radio background added: Fixsen et al. 2011 (ARCADE-2) measurements.
* Weighted sampling thinning of electromagnetic processes  (EMPairProduction,
  EMInverseComptonScattering, EMDoublePairProduction, EMTripletPairProduction).
* Planck JF12b variant of the JF12Field. See arXiv:1601.00546. Thanks to
  Mikhail Zotov for contributing.
* ParticleCollector can provide Candidates directly to ModuleList::run
* Basic file versioning of the data archive in CMakeLists.txt
* Python docstrings are generated automatically from doxygen documentation
* Photon field classes replaced the photon field enumerator,
  consequently, the new photon fields implementation follows the same logic as
  of the other modules making it is easier to introduce custom ones
* New class-based interface for turbulent fields introduced
* New turbulence modules implemented:
  - GridTurbulence (with the bendover scale) which should in general be used
    instead of initTurbulence (before, it was implemented as
    initTurbulenceWithBendover);
  - SimpleGridTurbulence which provides the exact field as initTurbulence;
  - HelicalGridTurbulence which provides the exact field as initHelicalTurbulence
  - PlaneWaveTurbulence a new algorithm based on Giacalone & Jokipii, 1999 and
    Tautz & Dosch, 2013.
* New CMake option: `BUILD_DOC` for building Doxygen & Sphinx docs


### Interface change:

* ParticleCollector::getAll() -> ParticleCollector::getContainer()
* Photon fields are no longer items of the PhotonField enumerator but independent
  classes that share the same interface, so instead of `CMB` one should use `CMB()`,
  instead of `IRB_Kneiske04` - `IRB_Kneiske04()`, etc.
* initTurbulenceWithBendover() removed (as it was just briefly present in the code)
  and replaced with GridTurbulence

### Features that are deprecated and will be removed after this release:

* Turbulence-related functions: initTurbulence, turbulentCorrelationLength,
  initHelicalTurbulence


## CRPropa v3.1.6

### Bug fixes:

* Fix of (#254): Redshift evolution in PhotoPionProduction
  The reshift evolution was always handled with simple scaling and never with
  the more accurate 2 dimensional interpolation.

### New features:

* New source feature SourceLambertDistributionOnSphere
  Simplifies simulations of scenarios with an initially isotropic and homogeneous
  distribution of cosmic rays on a sphere, e.g. for investigation of propagation
  of extagalactic cosmic rays in the Milky Way  (see issue #246 and pull
  request #247)
* For PhotoPionProduction now a two dimensional interpolation of the redshift
  evolution is available (see pull request  #255)
* A new break condition MinimumChargeNumber is added (see pull request #256)
* Vector3 now has index based access to its components. This improves
  interoperability with third party libraries, in particular with numpy arrays.
  (see pull request #262)
* Random seeds can be accessed from python (see pull request #263)
* New galactic magnetic field model by Terral & Ferriere (2017) (see pull request #258)
* Reimplementation of SOPHIA's photon field sampling used in
  PhotoPionProduction in c++, leading to a factor 2-3 speed up of the
  module (see pull request #260).
* Introducing a method, sophiaEvent(onProton, Eprimary, Ephoton), to
  directly call SOPHIA's event generator from python (see pull request #260).


## CRPropa v3.1.5

### Bug fixes:

* Fixed issue with secondaries in the PhotoPionProduction potentially relevant
  for primary energies above approx. 10**21 eV (See issue [#225]).
* Fix of azimuthal component of ArchimedeanSpiral Field (See commit 1f79e2c).
  Thanks to Leander Schlegel for reporting and providing a patch.

### New features:

* The PropagatorBP implements the Boris-Push algorithm as as alternative to
  the Cash-Karp integrator PropagatorCK. Thanks to Patrick Reichherzer for
  this contribution.
* A basic geometry system was added to e.g. restrict modules to a spatial region.
* Candidates now have weights.
* User can define custom candidate properties identified with a string (slow but sometimes handy).
* Random seeds can be stored in output files. Please note that perfect
  reproducibility of simulations is still not guaranteed when using multi
  cores.
* The 'ParticleCollector' allows in-memory storage of Candidates for
  collective-processing during a simulation.
* The SDE solver supports advection and adiabatic cooling.
* A selection of models for mass distributions in our Galaxy as first step of
  the development of a hadron-hadron interaction module was added.
  Thanks to Julien Dörner for implementing these models.
* Source distributions following the Galactic pulsar distribution and the
  Galactic SNR distributions are available.
* Turbulent magnetic fields can now be optionally helical
  (initHelicalTurbulence) or obey the homogeneous turbulence theory
  requirement (initTurbulenceWithBendover).
* Modified JF12 Galactic magnetic field model with a truly solenoidal disk
  spiral field and a smooth X field with parabolic field lines according to
  Kleimann et al. (arXiv:1809.07528). Thanks to Timo Schorlepp for sharing
  this code.

### Features that are deprecated and will be removed after this release:

* PhotonOutput1D is obsolete as the functionality is provided by the regular
  output modules (See #211).
* Future releases will use C++11 features. Outdated compilers will not be
  supported anymore.

### New plugins and resources linked on the webpages:

* ROOTOutput. This code has been moved from CRPropa to a plugin and is no
  longer maintained by us. If you want to maintain this code, please contact
  us.
* Data for the constrained 'Hackstein' models of the local Universe using
  initial conditions from the CLUES project. Thanks to Stefan Hackstein for
  sharing.

