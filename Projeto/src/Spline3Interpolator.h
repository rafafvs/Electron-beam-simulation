#ifndef H_Spline3Interpolator_H
#define H_Spline3Interpolator_H

#include "DataPoints.h"
#include "TF1.h"

class Spline3Interpolator : public DataPoints {

 public: 
  Spline3Interpolator(int N=0, double *x=NULL, double *y=NULL, TF1* fF0=NULL);
  ~Spline3Interpolator();

  double Interpolate(double x);
  double Derivative(double x);
  void Draw(); //draw everything (points and interpolation function)
  TF1* GetInterpolationFunction() {
    return FInterpolator;
  }

  void SetFunction(TF1*);
  void Print(string FILE=""); // print results

 private:
  void SetCurvatureLines ();
  double *K;
  bool K_is_set;
  double fInterpolator(double *fx, double *par) {
    return Interpolate(fx[0]);
  }
  TF1* FInterpolator; //interpolation function
  TF1* F0;  //eventual underlying function
};

#endif
