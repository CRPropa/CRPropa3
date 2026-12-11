/* 2: CRPropa headers and Python extensions */

/* Python slots */
%feature("python:slot", "sq_length", functype="lenfunc") __len__;
%feature("python:slot", "mp_subscript", functype="binaryfunc") __getitem__;
%feature("python:slot", "tp_iter", functype="unaryfunc") __iter__;
%feature("python:slot", "tp_iternext", functype="iternextfunc") __next__;

/* Include headers */

#ifdef CRPROPA_HAVE_QUIMBY
  %import (module="quimby") "quimby/Referenced.h"
  %import (module="quimby") "quimby/Vector3.h"
  %import (module="quimby") "quimby/MagneticField.h"
  //%import (module="quimby") quimby.i
#endif


%{
#include "CRPropa.h"
  // for usage of namespace in header files, necessary for keyword arguments with units
  using namespace crpropa;
%}

%{
  #include <iostream>
  #include <iomanip>
%}

%ignore operator<<;
%ignore operator>>;
%ignore *::operator=;
%ignore operator crpropa::Source*;
%ignore operator crpropa::SourceList*;
%ignore operator crpropa::SourceInterface*;
%ignore operator crpropa::SourceFeature*;
%ignore operator crpropa::Candidate*;
%ignore operator crpropa::Module*;
%ignore operator crpropa::ModuleList*;
%ignore operator crpropa::Observer*;
%ignore operator crpropa::ObserverFeature*;
%ignore operator crpropa::MagneticField*;
%ignore operator crpropa::PhotonField*;
%ignore operator crpropa::InteractionRates*;
%ignore operator crpropa::AdvectionField*;
%ignore operator crpropa::ParticleCollector*;
%ignore operator crpropa::Density*;
%ignore operator crpropa::CylindricalProjectionMap*;
%ignore operator crpropa::EmissionMap*;
%ignore operator crpropa::Grid< crpropa::Vector3< float > >*;
%ignore operator crpropa::Grid< crpropa::Vector3< double > >*;
%ignore operator crpropa::Grid< float >*;
%ignore operator crpropa::Grid< double >*;
%ignore crpropa::TextOutput::load;
%ignore crpropa::addReferenceIf;
%ignore crpropa::removeReferenceIf;
%ignore crpropa::removeReferenceNoDeleteIf;

%feature("ref")   crpropa::Referenced "$this->addReference();"
%feature("unref") crpropa::Referenced "$this->removeReference();"


%include "crpropa/Logging.h"

/* ignore public references and replace with attributes for Vector3d and Vector3f*/
%attribute(crpropa::Vector3<double>, double, x, getX, setX);
%attribute(crpropa::Vector3<double>, double, y, getY, setY);
%attribute(crpropa::Vector3<double>, double, z, getZ, setZ);
%attribute(crpropa::Vector3<float>, float, x, getX, setX);
%attribute(crpropa::Vector3<float>, float, y, getY, setY);
%attribute(crpropa::Vector3<float>, float, z, getZ, setZ);

/* implement array interface for numpy compatibility */
%feature("python:slot", "sq_length", functype="lenfunc") crpropa::Vector3::__len__;
%feature("python:slot", "mp_subscript", functype="binaryfunc") crpropa::Vector3::__getitem__;
%feature("python:slot", "mp_ass_subscript", functype="objobjargproc") crpropa::Vector3::__setitem__;
%typemap(directorin,numinputs=1) (const double *v) {
  npy_intp dim = 3;
  $input = PyArray_SimpleNewFromData(1, &dim, NPY_DOUBLE, (void *)$1);
}
%ignore crpropa::Vector3::data;

%include "crpropa/Vector3.h"

%exception crpropa::Vector3::__getitem__ {
  try {
    $action
  } catch (RangeError) {
    SWIG_exception(SWIG_IndexError, "Index out of bounds");
    return NULL;
  }
}

%exception crpropa::Vector3::__setitem__ {
  try {
    $action
  } catch (RangeError) {
    SWIG_exception(SWIG_IndexError, "Index out of bounds");
    return NULL;
  }
}

%nothread;
%feature("kwargs") __array__;
%extend crpropa::Vector3 {
  double __getitem__(size_t i) {
    if(i > 2) {
        throw RangeError();
    }

    return $self->data[i];
  }

  int __setitem__(size_t i, T value) {
    if(i > 2) {
      throw RangeError();
    }

    $self->data[i] = value;
    return 0;
  }

  size_t __len__() {
    return 3;
  }
  
  /// initialize the vector from a numpy array
  Vector3(PyObject* inputObject) {
    if (
      !PyArray_Check(inputObject) 
      && !(PySequence_Check(inputObject) && PySequence_Size(inputObject) == 3 && typeid(T)==typeid(double))
      ) {
      if (typeid(T)==typeid(double)) throw std::runtime_error("Expected a float, numpy array or Sequence[float] as input");
      if (typeid(T)==typeid(float)) throw std::runtime_error("Expected a float or numpy array as input");
    }

    Vector3<T> *newVec = new Vector3<T>();
    // check if input is a numpy array
    if (PyArray_Check(inputObject)) {

      // convert to PyArrayObject
      PyArrayObject *array = (PyArrayObject*)PyArray_FROM_O(inputObject); 

      // chek dimensions
      if (PyArray_NDIM(array) != 1 || PyArray_DIM(array, 0) != 3) {
        throw std::runtime_error("Expected a 1D array of length 3");
      }

      // handle different numpy dtypes
      if (PyArray_TYPE(array) == NPY_DOUBLE) {
        // convert pyarray data 
        double *dataPtr = (double *)PyArray_DATA(array);
        newVec->data[0] = dataPtr[0];
        newVec->data[1] = dataPtr[1];
        newVec->data[2] = dataPtr[2];
      } else if (PyArray_TYPE(array) == NPY_FLOAT) {
        // convert pyarray data 
        float *dataPtr = (float *)PyArray_DATA(array);
        newVec->data[0] = dataPtr[0];
        newVec->data[1] = dataPtr[1];
        newVec->data[2] = dataPtr[2];
      } else if (PyArray_TYPE(array) == NPY_INT32) {
        // convert pyarray data 
        int *dataPtr = (int *)PyArray_DATA(array);
        newVec->data[0] = static_cast<T>(dataPtr[0]);
        newVec->data[1] = static_cast<T>(dataPtr[1]);
        newVec->data[2] = static_cast<T>(dataPtr[2]);
      } else if (PyArray_TYPE(array) == NPY_INT64) {
        // convert pyarray data 
        long long *dataPtr = (long long *)PyArray_DATA(array);
        newVec->data[0] = static_cast<T>(dataPtr[0]);
        newVec->data[1] = static_cast<T>(dataPtr[1]);
        newVec->data[2] = static_cast<T>(dataPtr[2]);
      } else {
        throw std::runtime_error("Unsupported numpy array dtype");
      }

      // free the reference to the numpy array
      Py_DECREF(array);
    } else if (PySequence_Check(inputObject) && PySequence_Size(inputObject) == 3 && typeid(T)==typeid(double)) {
      // Handle tuples and lists
      PyObject* item0 = PySequence_GetItem(inputObject, 0);
      PyObject* item1 = PySequence_GetItem(inputObject, 1);
      PyObject* item2 = PySequence_GetItem(inputObject, 2);

      // Convert each element to double
      newVec->data[0] = PyFloat_AsDouble(item0);
      newVec->data[1] = PyFloat_AsDouble(item1);
      newVec->data[2] = PyFloat_AsDouble(item2);

      Py_XDECREF(item0);
      Py_XDECREF(item1);
      Py_XDECREF(item2);

      if (PyErr_Occurred()) {
          throw std::runtime_error("Sequence elements must be numbers");
      }

    }

    return newVec;
  }

  PyObject* __array__(PyObject* dtype = Py_None, PyObject* copy = Py_None) {
    npy_intp dims[1] = {3};
    PyObject* arr;
    if (typeid(T) == typeid(double)) {
      arr = PyArray_SimpleNew(1, dims, NPY_DOUBLE);
    } else if (typeid(T) == typeid(float)) {
      arr = PyArray_SimpleNew(1, dims, NPY_FLOAT);
    }
    if (!arr) return NULL;

    T* data = (T*)PyArray_DATA((PyArrayObject*)arr);
    data[0] = (T)$self->x;
    data[1] = (T)$self->y;
    data[2] = (T)$self->z;

    if (dtype != Py_None) {
      PyArray_Descr* descr = NULL;
      if (!PyArray_DescrConverter(dtype, &descr)) {
        Py_DECREF(arr);
        return NULL;
      }
      // steals the reference to descr
      PyObject* casted = PyArray_CastToType((PyArrayObject*)arr, descr, 0);
      Py_DECREF(arr);
      return casted;
    }
    return arr;
  }
}

%feature("python:slot", "tp_str", functype="reprfunc") crpropa::Vector3::getDescription();
%feature("python:slot", "tp_repr", functype="reprfunc") crpropa::Vector3::getDescription();

%template(Vector3d) crpropa::Vector3<double>;
%template(Vector3f) crpropa::Vector3<float>;
%thread;

%include "crpropa/Referenced.h"
%include "crpropa/Units.h"
%include "crpropa/Common.h"
%include "crpropa/Cosmology.h"
%template(RandomSeed) std::vector<uint32_t>;
%template(RandomSeedThreads) std::vector< std::vector<uint32_t> >;
%include "crpropa/Random.h"
%include "crpropa/ParticleState.h"
%include "crpropa/ParticleID.h"
%include "crpropa/ParticleMass.h"
%include "crpropa/Version.h"

%import "crpropa/Variant.h"

/* override Candidate::getProperty() */
%ignore crpropa::Candidate::getProperty(const std::string &) const;

%nothread; /* disable threading for extend*/
%extend crpropa::Candidate {
  PyObject * getProperty(PyObject* name) {

    std::string input;

    if (PyUnicode_Check(name)) {
      input = PyUnicode_AsUTF8(name);
    } else if (PyBytes_Check(name)){
      input = PyBytes_AsString(name);
    } else {
      PyErr_SetString(PyExc_TypeError, "The argument of getProperty() must be a string/unicode object!");
      return NULL;
    }

    crpropa::Variant value = $self->getProperty(input);

    // implement this conversion here and not in the Variant as
    // __asPythonObject, as extensions cannot be called from extension.
    switch (value.getType()) {
      case crpropa::Variant::TYPE_NONE:
        Py_INCREF(Py_None);
        return Py_None;
      case crpropa::Variant::TYPE_BOOL:
        if (value.toBool()) {
          Py_RETURN_TRUE;
        } else {
          Py_RETURN_FALSE;
        }
      case crpropa::Variant::TYPE_CHAR:
      case crpropa::Variant::TYPE_UCHAR:
      case crpropa::Variant::TYPE_INT16:
      case crpropa::Variant::TYPE_UINT16:
      case crpropa::Variant::TYPE_INT32:
      case crpropa::Variant::TYPE_UINT32:
      case crpropa::Variant::TYPE_INT64:
        return PyLong_FromLongLong(value.toInt64());
      case crpropa::Variant::TYPE_UINT64:
        return PyLong_FromUnsignedLongLong(value.toUInt64());
      case crpropa::Variant::TYPE_FLOAT:
      case crpropa::Variant::TYPE_DOUBLE:
      case crpropa::Variant::TYPE_LONGDOUBLE:
        return PyFloat_FromDouble(value.toDouble());
      case crpropa::Variant::TYPE_STRING:
        return PyUnicode_FromString(value.toString().c_str());
      case crpropa::Variant::TYPE_COMPLEXF:
      case crpropa::Variant::TYPE_COMPLEXD: {
        std::complex<double> complexValue = value.toComplexDouble();
        return PyComplex_FromDoubles(complexValue.real(), complexValue.imag());
      }
      default:
        std::cerr << "ERROR: Unknown Type: " << value.getTypeName() << std::endl;
        PyErr_Format(PyExc_TypeError, "Unsupported candidate property type '%s'", value.getTypeName());
        return NULL;
    }
  }

  PyObject * setProperty(PyObject * name, PyObject * value) {

    std::string input;

    if (PyUnicode_Check(name)){
      input = PyUnicode_AsUTF8(name);
    } else {
      std::cerr << "ERROR: The argument of setProperty() must be a string/unicode object!" << std::endl;
      return NULL;
    }

    if (value == Py_None) {
      $self->setProperty(input, crpropa::Variant());
      Py_RETURN_TRUE;
    } else if (PyBool_Check(value)) {
      if(value == Py_True) {
        $self->setProperty(input, true);
      } else {
        $self->setProperty(input, false);
      }
      Py_RETURN_TRUE;
    } else if (PyLong_Check(value)) {
      $self->setProperty(input, crpropa::Variant::fromUInt64(PyLong_AsLong(value)));
      Py_RETURN_TRUE;
    } else if (PyFloat_Check(value)) {
      $self->setProperty(input, crpropa::Variant::fromDouble(PyFloat_AsDouble(value)));
      Py_RETURN_TRUE;
    } else if (PyUnicode_Check(value)){
      $self->setProperty(input, PyUnicode_AsUTF8(value));
      Py_RETURN_TRUE;
    } else {
      PyObject *t = PyObject_Str(PyObject_Type(value));
      std::string ot = PyUnicode_AsUTF8(t);
      std::cerr << "ERROR: Unknown Type: " << ot << std::endl;
      return NULL;
    }
  }
};
%thread; /* reenable threading */


%template(CandidateVector) std::vector< crpropa::ref_ptr<crpropa::Candidate> >;
%template(CandidateRefPtr) crpropa::ref_ptr<crpropa::Candidate>;
%include "crpropa/Candidate.h"

%implicitconv crpropa::ref_ptr<crpropa::Surface>;
%template(SurfaceRefPtr) crpropa::ref_ptr<crpropa::Surface>;
%feature("director") crpropa::Surface;
%include "crpropa/Geometry.h"

%template(ModuleRefPtr) crpropa::ref_ptr<crpropa::Module>;
%template(stdModuleList) std::list< crpropa::ref_ptr<crpropa::Module> >;
%feature("director") crpropa::Module;
%feature("director") crpropa::AbstractCondition;
%include "crpropa/Module.h"

%template(OutputRefPtr) crpropa::ref_ptr<Output>;
%feature("director") crpropa::Output;
%ignore crpropa::Output::dumpIndexList(std::vector<int>);
%include "crpropa/module/Output.h"

%implicitconv crpropa::ref_ptr<crpropa::MagneticField>;
%template(MagneticFieldRefPtr) crpropa::ref_ptr<crpropa::MagneticField>;
%feature("director") crpropa::MagneticField;
%include "crpropa/magneticField/MagneticField.h"

%implicitconv crpropa::ref_ptr<crpropa::PhotonField>;
%template(PhotonFieldRefPtr) crpropa::ref_ptr<crpropa::PhotonField>;
%feature("director") crpropa::PhotonField;
%include "crpropa/PhotonBackground.h"

%implicitconv crpropa::ref_ptr<crpropa::InteractionRates>;
%template(InteractionRatesRefPtr) crpropa::ref_ptr<crpropa::InteractionRates>;
%feature("director") crpropa::InteractionRates;
%include "crpropa/InteractionRates.h"

%implicitconv crpropa::ref_ptr<crpropa::AdvectionField>;
%template(AdvectionFieldRefPtr) crpropa::ref_ptr<crpropa::AdvectionField>;
%feature("director") crpropa::AdvectionField;
%include "crpropa/advectionField/AdvectionField.h"

%implicitconv crpropa::ref_ptr<crpropa::Density>;
%template(DensityRefPtr) crpropa::ref_ptr<crpropa::Density>;
%feature("director") crpropa::Density;
%include "crpropa/massDistribution/Density.h"

%include "crpropa/Grid.h"
%include "crpropa/GridTools.h"

%template(Array3d) std::array<double, 3>;
%template(Array3f) std::array<float, 3>;

%implicitconv crpropa::ref_ptr<crpropa::Grid<crpropa::Vector3<float> > >;
%template(Grid3fRefPtr) crpropa::ref_ptr<crpropa::Grid<crpropa::Vector3<float> > >;
%template(Grid3f) crpropa::Grid<crpropa::Vector3<float> >;

%implicitconv crpropa::ref_ptr<crpropa::Grid<crpropa::Vector3<double> > >;
%template(Grid3dRefPtr) crpropa::ref_ptr<crpropa::Grid<crpropa::Vector3<double> > >;
%template(Grid3d) crpropa::Grid<crpropa::Vector3<double> >;

%implicitconv crpropa::ref_ptr<crpropa::Grid<float> >;
%template(Grid1fRefPtr) crpropa::ref_ptr<crpropa::Grid<float> >;
%template(Grid1f) crpropa::Grid<float>;

%implicitconv crpropa::ref_ptr<crpropa::Grid<double> >;
%template(Grid1dRefPtr) crpropa::ref_ptr<crpropa::Grid<double> >;
%template(Grid1d) crpropa::Grid<double>;

%implicitconv std::pair<std::vector<int>, std::vector<float> >;
%template(PairIntFloat) std::pair<int, float>;
%template(PairVector) std::vector<std::pair<int, float> >;

%include "crpropa/EmissionMap.h"
%implicitconv crpropa::ref_ptr<crpropa::EmissionMap>;
%template(EmissionMapRefPtr) crpropa::ref_ptr<crpropa::EmissionMap>;
%implicitconv crpropa::ref_ptr<crpropa::CylindricalProjectionMap>;
%template(CylindricalProjectionMapRefPtr) crpropa::ref_ptr<crpropa::CylindricalProjectionMap>;

%include "crpropa/advectionField/TimeDependentAdvectionField.h"
%include "crpropa/magneticField/MagneticFieldGrid.h"
%include "crpropa/magneticField/GalacticMagneticField.h"
%feature("notabstract") QuimbyMagneticFieldAdapter;
%include "crpropa/magneticField/QuimbyMagneticField.h"
%include "crpropa/magneticField/JF12Field.h"
%include "crpropa/magneticField/JF12FieldSolenoidal.h"
%include "crpropa/magneticField/PolarizedSingleModeMagneticField.h"
%include "crpropa/magneticField/PT11Field.h"
%include "crpropa/magneticField/TF17Field.h"
%include "crpropa/magneticField/UF23Field.h"
%include "crpropa/magneticField/KST24Field.h"
%include "crpropa/magneticField/ArchimedeanSpiralField.h"
%include "crpropa/magneticField/CMZField.h"
%include "crpropa/magneticField/turbulentField/TurbulentField.h"
%include "crpropa/magneticField/turbulentField/GridTurbulence.h"
%include "crpropa/magneticField/turbulentField/SimpleGridTurbulence.h"
%include "crpropa/magneticField/turbulentField/HelicalGridTurbulence.h"
%include "crpropa/magneticField/turbulentField/PlaneWaveTurbulence.h"
%include "crpropa/magneticField/UF26Field.h"
%include "crpropa/module/BreakCondition.h"
%include "crpropa/module/Boundary.h"

%feature("director") crpropa::Observer;
%feature("director") crpropa::ObserverFeature;
%include "crpropa/module/Observer.h"
%include "crpropa/module/SimplePropagation.h"
%include "crpropa/module/PropagationCK.h"
%include "crpropa/module/PropagationBP.h"

%ignore crpropa::Output::enableProperty(const std::string &property, const Variant& defaultValue, const std::string &comment = "");
%extend crpropa::Output{
  PyObject* enableProperty(const std::string &name, PyObject* defaultValue, const std::string &comment="") {

    if (defaultValue == Py_None) {
      Py_RETURN_TRUE;
    } else if (PyBool_Check(defaultValue)) {
      if(defaultValue == Py_True) {
        $self->enableProperty(name, true, comment);
      } else {
        $self->enableProperty(name, false, comment);
      }
      Py_RETURN_TRUE;
    } else if (PyLong_Check(defaultValue)) {
      $self->enableProperty(name, crpropa::Variant::fromInt64(PyLong_AsLong(defaultValue)), comment);
      Py_RETURN_TRUE;
    } else if (PyFloat_Check(defaultValue)) {
      $self->enableProperty(name, crpropa::Variant::fromDouble(PyFloat_AsDouble(defaultValue)), comment);
      Py_RETURN_TRUE;
    } else if (PyUnicode_Check(defaultValue)){
      std::string ss = PyUnicode_AsUTF8(defaultValue);
      $self->enableProperty(name, ss, comment);
      Py_RETURN_TRUE;
    } else {
      PyObject* t = PyObject_Str(PyObject_Type(defaultValue));
      std::string ot = PyUnicode_AsUTF8(t);
      std::cerr << "ERROR: Unknown Type: " << ot << std::endl;
      return NULL;
    }

  }
}

%include "crpropa/module/DiffusionSDE.h"
%include "crpropa/module/TextOutput.h"
%include "crpropa/module/HDF5Output.h"
%include "crpropa/module/OutputShell.h"
%include "crpropa/module/NuclearDecay.h"
%include "crpropa/module/ElectronPairProduction.h"
%include "crpropa/module/PhotoPionProduction.h"
%include "crpropa/module/PhotoDisintegration.h"
%include "crpropa/module/ElasticScattering.h"
%include "crpropa/module/Redshift.h"
%include "crpropa/module/RestrictToRegion.h"
%include "crpropa/module/EMPairProduction.h"
%include "crpropa/module/EMDoublePairProduction.h"
%include "crpropa/module/EMTripletPairProduction.h"
%include "crpropa/module/EMInverseComptonScattering.h"
%include "crpropa/module/SynchrotronRadiation.h"
%include "crpropa/module/AdiabaticCooling.h"
%include "crpropa/module/MomentumDiffusion.h"
%include "crpropa/module/CandidateSplitting.h"

%template(IntSet) std::set<int>;
%include "crpropa/module/Tools.h"

%implicitconv crpropa::ref_ptr<crpropa::SourceInterface>;
%template(SourceInterfaceRefPtr) crpropa::ref_ptr<crpropa::SourceInterface>;
%feature("director") crpropa::SourceInterface;
%implicitconv crpropa::ref_ptr<crpropa::SourceFeature>;
%template(SourceFeatureRefPtr) crpropa::ref_ptr<crpropa::SourceFeature>;
%feature("director") crpropa::SourceFeature;
%include "crpropa/Source.h"

%inline %{
  class ModuleListIterator {
    public:
      ModuleListIterator(
        crpropa::ModuleList::iterator _cur,
        crpropa::ModuleList::iterator _end) :
          cur(_cur), end(_end) {
          }
      ModuleListIterator* __iter__() {
        return this;
      }
      crpropa::ModuleList::iterator cur;
      crpropa::ModuleList::iterator end;
    };
%}

%extend ModuleListIterator {
  crpropa::ref_ptr<crpropa::Module>& __next__() {
    if ($self->cur != $self->end) {
      return *$self->cur++;
    }
    throw StopIterator();
  }
}

%extend crpropa::ModuleList {
  ModuleListIterator __iter__() {
    return ModuleListIterator($self->begin(), $self->end());
  }

  crpropa::ref_ptr<crpropa::Module> __getitem__(size_t i) {
    if (i >= $self->size()) {
            throw RangeError();
    }
    return (*($self))[i];
  }

  size_t __len__() {
    return $self->size();
  }
};

%template(ModuleListRefPtr) crpropa::ref_ptr<crpropa::ModuleList>;
%include "crpropa/ModuleList.h"

%template(ParticleCollectorRefPtr) crpropa::ref_ptr<crpropa::ParticleCollector>;

%inline %{
  class ParticleCollectorIterator {
    public:
    ParticleCollectorIterator(
      crpropa::ParticleCollector::iterator _cur,
      crpropa::ParticleCollector::iterator _end) :
        cur(_cur), end(_end) {
        }
    ParticleCollectorIterator* __iter__() {
      return this;
    }
    crpropa::ParticleCollector::iterator cur;
    crpropa::ParticleCollector::iterator end;
  };
%}

%extend ParticleCollectorIterator {
  crpropa::ref_ptr<crpropa::Candidate>& __next__() {
    if ($self->cur != $self->end) {
      return *$self->cur++;
    }
    throw StopIterator();
  }
}

%extend crpropa::ParticleCollector {
  ParticleCollectorIterator __iter__() {
    return ParticleCollectorIterator($self->begin(), $self->end());
  }

  crpropa::ref_ptr<crpropa::Candidate> __getitem__(size_t i) {
    if (i >= $self->size()) {
      throw RangeError();
    }
    return (*($self))[i];
  }

  std::vector<crpropa::ref_ptr<crpropa::Candidate>> __getitem__(PyObject *param) {
    std::vector< crpropa::ref_ptr<crpropa::Candidate> > result;

    if (PySlice_Check(param)) {
      Py_ssize_t len = 0, start = 0, stop = 0, step = 0, slicelength = 0, i = 0;
      len = $self->size();

      PySlice_GetIndicesEx(param, len, &start, &stop, &step, &slicelength);

      for(crpropa::ParticleCollector::iterator itr = $self->begin(); itr != $self->end(); ++itr) {
        if(i >= start && i < stop) {
          result.push_back(itr->get());
        }
        ++i;
      }
      return result;

    } else {
      throw RangeError();
    }
  }

  size_t __len__() {
    return $self->size();
  }
};

%include "crpropa/module/ParticleCollector.h"
%include "crpropa/massDistribution/Density.h"
%include "crpropa/massDistribution/Nakanishi.h"
%include "crpropa/massDistribution/Cordes.h"
%include "crpropa/massDistribution/Ferriere.h"
%include "crpropa/massDistribution/Massdistribution.h"
%include "crpropa/massDistribution/ConstantDensity.h"


%template(StepLengthModifierRefPtr) crpropa::ref_ptr<crpropa::StepLengthModifier>;
%feature("director") crpropa::StepLengthModifier;
%include "crpropa/module/Acceleration.h"
