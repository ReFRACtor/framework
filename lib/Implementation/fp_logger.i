%include "fp_common.i"
%{
#include "fp_logger.h"
#include "python_exception.h"
%}

%{
#include "fp_exception.h"
#include <boost/algorithm/string.hpp>

namespace FullPhysics {
class PythonFpLogger : public LogImp {
public:
  PythonFpLogger(PyObject* Obj)
  {
    logger = Obj;
    Py_INCREF(logger);
  }
  virtual ~PythonFpLogger()
  {
    Py_DECREF(logger);
  }
  virtual void flush(log_level l)
  {
    std::string s = os.str();
    boost::trim(s);
    os.str("");
    const char* method = nullptr;
    switch(l) {
    case LogImp::DEBUG:
      method = "debug";
      break;
    case LogImp::INFO:
      method = "info";
      break;
    case LogImp::WARNING:
      method = "warning";
      break;
    case LogImp::ERROR:
      method = "error";
      break;
    case LogImp::FATAL:
      method = "critical";
      break;
    default:
      throw Exception("Unknown log level");
    }
    // The message may be written while a Python error is on its way, from a
    // director's method that raised: the logger must not see it, and it must
    // still be there afterwards.
    PyObject* pending = PyErr_GetRaisedException();
    // "replace": a message with a file name need not be UTF-8
    PyObject* text = PyUnicode_DecodeUTF8(s.data(), static_cast<Py_ssize_t>(s.size()), "replace");
    PyObject* res = (text ? PyObject_CallMethod(logger, method, "O", text) : nullptr);
    Py_XDECREF(text);
    if(!res) {
      Py_XDECREF(pending);
      throw PythonException();
    }
    Py_DECREF(res);
    if(pending)
      PyErr_SetRaisedException(pending);
  }
  virtual std::ostream* stream() {return 0;}
  static void turn_on_logger(PyObject* Obj)
  {
    FullPhysics::Logger::set_implementation(new FullPhysics::PythonFpLogger(Obj));
  }
  static void turn_off_logger()
  {
    FullPhysics::Logger::set_implementation(0);
  }
private:
  PyObject* logger;
};
}
%}
%base_import(logger)
%fp_shared_ptr(FullPhysics::FpLogger);
%fp_shared_ptr(FullPhysics::PythonFpLogger);

namespace FullPhysics {
class FpLogger : public LogImp {
public:
  FpLogger(int Verbosity_level = LogImp::INFO);
  virtual void flush(log_level l);
  %extend {
    static void turn_on_logger()
    {
      FullPhysics::Logger::set_implementation(new FullPhysics::FpLogger);
    }
    static void turn_off_logger()
    {
      FullPhysics::Logger::set_implementation(0);
    }
  }
};

// python_logger.py turns this off with atexit: the C++ destructors run after
// Python has shut down, too late to give up the reference to the logger.

class PythonFpLogger : public LogImp {
public:
  PythonFpLogger(PyObject* Obj);
  virtual void flush(log_level l);
  static void turn_on_logger(PyObject* Obj);
  static void turn_off_logger();
};
}

%init %{
  FullPhysics::Logger::set_implementation(new FullPhysics::FpLogger);
%}

