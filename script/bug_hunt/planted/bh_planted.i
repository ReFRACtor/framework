// The planted bugs of the typed probe, a module of its own (planted/build.sh).
%module bh_planted
%include <std_string.i>
%{
#include <cstdlib>
#include <string>
class Unchecked {
public:
  Unchecked() : d(new double[3]()) {}
  double at(int I) const { return d[I]; } // planted: no check
  double fine(int I) const { return I; }
private:
  double* d;
};
class Stops {
public:
  void stop_on_empty(const std::string& S) const { if(S.empty()) std::exit(0); } // planted
  static void spin(double X) { while(X != X) {} } // planted: never ends for NaN
};
%}
class Unchecked {
public:
  Unchecked();
  double at(int I) const;
  double fine(int I) const;
};
class Stops {
public:
  void stop_on_empty(const std::string& S) const;
  static void spin(double X);
};
