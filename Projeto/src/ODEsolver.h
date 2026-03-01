#ifndef H_ODESOLVER_H
#define H_ODESOLVER_H

#include "ODEpoint.h"
#include "TFormula.h"
#include <string>

class ODEsolver{
 public:
  ODEsolver(){}
  ODEsolver(std::vector<TFormula> Form);
  ~ODEsolver();
  
  std::vector<ODEpoint> Eulersolver(const ODEpoint& P0, double xmin, double xmax, double h_step);
  std::vector<ODEpoint> RK2solver(const ODEpoint& P0, double xmin, double xmax, double h_step);
  std::vector<ODEpoint> RK4solver(const ODEpoint& P0, double xmin, double xmax, double h_step);
  std::vector<ODEpoint> RK4_AdapStep(const ODEpoint& P0, double xmin, double xmax, double h_step);
  std::vector<ODEpoint> Heun(const ODEpoint& P0, double xmin, double xmax, double h_step); 
  
  std::vector<TFormula>& Get_Formula () {return F;}
  void SetODEfunc(std::vector<TFormula> Form);
  void Draw (std::vector<ODEpoint>, std::string);
  
 private:
  ODEpoint Heun_iterator (const ODEpoint&, double step);
  ODEpoint EULER_iterator (const ODEpoint&, double step);
  ODEpoint RK2_iterator (const ODEpoint&, double step);
  ODEpoint RK4_AS_iterator(const ODEpoint&, double step, std::vector<std::vector<double> >& K);
  ODEpoint RK4_iterator(const ODEpoint&, double step);
  
  std::vector<TFormula> F;
};

#endif
