#include <iostream>
#include "PIC.h"

using namespace std;

/* ~~~ FINAL PROJECT ~~~
 * ->Authors: B02 - João Palma (93390), Rafael Valente (94000)
 * ->Input: ./main <simulation time [DEFAULT=60]> <system length [DEFAULT=50]>
 * ->Objectives: 
 *   - Studying the time evolution of a system of two beams of a given number 
 * of electrons inside a finite one dimensional box, for which electrical 
 * interactions hold true;
 *   - Understanding what determines whether the described system is stable or
 * unstable;
 *   - Collecting data regarding different physical quantities;
 *   - Perfecting previously developed algorithms to meet the expected 
 * efficiency of the program.
 */

int main (int argc, char ** argv)
{
  double xmin = 0.; // Lower spacial bound
  double xmax = 50.; // Upper spacial bound
  int Npart = 100000; // Number of particles
  int ngrid = 1000; // Number of grid points for discretization
  double dt = 0.04; // Time step
  int Niter = 1500; // Number of time iterations (1500 <=> 60 units of time)

  // Tests to the arguments provided
  if (argc > 3)
    {
      cout << endl;
      cout << "  ./main  <sim_time>  <system_length>" << endl;
      cout << "  ./main  <sim_time>    [L = 50]" << endl;
      cout << "  ./main  [t = 60.0]    [L = 50]" << endl;
      cout << endl;
      return 1;
    }

  if (argc >= 2)
    {
      double time;
      if (sscanf (argv[1], "%lf", &time) != 1)
	{
	  cout << endl;
	  cout << "  ./main  <sim_time>  <system_length>" << endl;
	  cout << "  ./main  <sim_time>    [L = 50]" << endl;
	  cout << "  ./main  [t = 60.0]    [L = 50]" << endl;
	  cout << endl;
	  return 1;
	}
      Niter = (int)(time/dt);
    }

  if (argc == 3)
    if (sscanf (argv[2], "%lf", &xmax) != 1)
      {
	cout << endl;
	cout << "  ./main  <sim_time>  <system_length>" << endl;
	cout << "  ./main  <sim_time>    [L = 50]" << endl;
	cout << "  ./main  [t = 60.0]    [L = 50]" << endl;
	cout << endl;
	return 1;
      }
  
  // Beam velocity vector (in absolute value signal taken into account
  // internally)
  vector<double> velvec (2);
  velvec[0]=5; //velocity of first beam (negative)
  velvec[1]=5; //velocity of second beam (positive)
  
  bool plot = true; // Boolean for saving/animating plots

  // Call of the copy constructor and creation of a PIC object
  PIC twofluid = PIC (velvec, Npart, xmin, xmax, ngrid);

  // Initial condition setup
  twofluid.FdistV(velvec, true);
  twofluid.Plot_Phase_Space(true, true);
  twofluid.Density(true, true);
  twofluid.Poisson(true, true);

  // Cycle of time iterations
  for (int i = 0; i < Niter; i++)
    {
      // Saving a plot/adding to the gif animation once every 3 time iterations.
      // Open to modifications.
      if (i%3 == 2)
	plot = true;
      else
	plot = false;
      
      twofluid.TimeStep(dt);
      twofluid.Density(plot, plot);
      twofluid.Poisson(plot, plot);
      twofluid.Plot_Phase_Space(plot, plot);
    }
  
  return 0;
}

// OUTPUT: all files generated have the following format:
//
//  Images:           L[l]_[type][n].eps
//  Gif animations:   L[l]_[type]Final.gif
//
// In which:
// [l]   -> lenght of the system (converted to int)
// [type]-> VelocityDistribution, AnalyticalFv, PhaseSpace, Density, Potential
// [n]   -> number of plot (of its type, indexed to 0)
