#ifndef H_PIC_H
#define H_PIC_H

#include <vector>
#include "ODEpoint.h"
#include "ODEsolver.h"

#include "TF1.h"
#include "TFormula.h"

class PIC
{
 public:
  // Constructors/destructors
  PIC (std::vector<double> velocity,
       int Npart=1000,
       double xmin=0.,
       double xmax=1.,
       int ngrid=100);
  
  ~PIC ();

  // Functions for physical 
  void FdistV (std::vector<double> veloc, bool save_plot, bool show_plot = false);
  void Plot_Phase_Space (bool save_plot, bool animate_plot = false, bool show_plot = false);
  void Density (bool save_plot, bool animate_plot = false, bool show_plot = false);
  void Poisson (bool save_plot, bool animate_plot = false, bool show_plot = false);
  void TimeStep (double dt);

 private:
  // Particle data
  int Npart;
  double *position;
  double *velocity;
 
  // Discretization data 
  int Ngrid;
  double *grid;
  double *density;
  double *potential;

  //Normalization constants
  double N0; // Density normalization constant

  //Formulae
  TF1 *Fv;
  std::vector<TFormula> ODE_pos;
 
  //Useful quantities
  double xmin;
  double xmax;
  double h; // dx
  double L; // Length of the system
  double current_time;

  //TApplication stuff
  int N_show_plot;
};

#endif

  
