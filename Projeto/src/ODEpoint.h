#ifndef H_ODEPOINT_H
#define H_ODEPOINT_H

#include <vector>

class ODEpoint {
 public:
  ODEpoint();
  ODEpoint(double, std::vector<double>);
  ODEpoint(double, double*, int);
  ODEpoint(const ODEpoint&);
  ~ODEpoint();
 
  double Get_Time () const;
  std::vector<double> Get_Var_vec() const;
  double* Get_Var_ptr() const;
  double* Get_VarTime() const;
  int GetNdim() const;
 
  void Set_Time (double);
  void Set_Var(std::vector<double>);
  void Set_Var(double*, int);
  
 
  ODEpoint& operator=(const ODEpoint&);
  ODEpoint operator+(const ODEpoint&) const;
  ODEpoint operator-(const ODEpoint&) const;
  ODEpoint operator*(const double) const;

  double& operator[](int i);
  const double& operator[](int i) const;
  
  void Print() const;
  
 private:
  double t;
  std::vector<double> var;
  int Ndim;
};

#endif
