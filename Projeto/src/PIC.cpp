// Previously developed headers
#include "PIC.h"
#include "Spline3Interpolator.h"
#include "EqSolver.h"
// Calling internally vec.h, FCmatrix.h, FCmatrixFull.h, FCmatrixBanded.h,
// DataPoints.h

// ROOT headers
#include "TRandom3.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TGraph.h"
#include "TAxis.h"
#include "TApplication.h"
#include "TStyle.h"

// c/cpp headers
#include <iostream>
#include <cstdlib>
#include <cmath>

using namespace std;



// Function: PIC::PIC (CONSTUCTOR)
// Input: a vector with the two beam velocities (in absolute value), the first
//        one will be the negative velocity beam, the second the positive.
//        The number of particles being considered inside the system, the lower
//        and upper spacial bounds and the number of grid points considered for
//        the discretization.
// Output: -
// Objectives:
//   - Create a PIC object, and assign every physical values needed for starting
//  the simulation

PIC::PIC (vector<double> velocities, int Np, double xm, double xM, int ngrid)
{
  // Just to ensure bounds are ordered
  if (xm > xM)
    {
      double i = xm;
      xm = xM;
      xM = i;
    }

  // Object member filling
  Npart = Np;
  xmin = xm;
  xmax = xM;
  Ngrid = ngrid;

  L = xmax-xmin;
  h = L/(double) Ngrid;

  // Formula definition
  
  // The distribution for velocities F(v) does not have an antiderivative, but
  // its integral over all reals is sqrt(8pi): dividing by that value defines
  // the corresponding PDF.
  // It is defined over all possible values of velocities, but for values with
  // absolute value beyond 20 the corresponding probability is almost indistin-
  // guishable from 0, allowing virtual boudaries at -20 and 20 for ROOT TF1
  // formula definition, without inducing errors
  
  TF1 *F = new TF1 ("Fv", "(exp(-pow(x-[0],2)/2)+exp(-pow(x+[1],2)/2))/sqrt(8*[2])", -20, 20, NULL);
  Fv = F;

  // r'' = -E =>
  // r' = v and v' = -E

  ODE_pos.push_back (TFormula ("x'", "x[2]"));
  ODE_pos.push_back (TFormula ("v'", "-[3]"));

  // Memory allocation

  position = new double[Npart];
  velocity = new double[Npart];

  grid = new double[Ngrid+1];
  density = new double[Ngrid+1];
  potential = new double[Ngrid+1];

  // Cycle for which the entire length considered is split into Ngrid equal
  // sub-intervals. Vector grid is filled with the boundary positions of each
  // sub-interval. Given that for our system particles exiting xmin/xmax will
  // end up on the opposite side of the system, only one entry is considered for
  // both - grid[0] - as xmin is equivalent to xmax.

  for (int i = 0; i < Ngrid; i++)
    grid[i] = xmin + h*(double)i;
  
  grid[Ngrid] = xmax;

  // Initializing the time of simulation to 0
  current_time = 0;

  // N0 = average electronic density = No of total particles/Volume (~Length) 
  N0 = ((double)Npart)/L;

  // Variable couting the number of plots shown on screen throughout the simula-
  // tion
  N_show_plot = 0;
}



// Function: PIC::~PIC [DESTRUCTOR]
// Input: -
// Output: -
// Objectives:
//   - Deallocate all memory used

PIC::~PIC()
{
  delete[] position;
  delete[] velocity;
  
  delete[] grid;
  delete[] density;
  delete[] potential;
  
  delete Fv;
}



// Function: PIC::FdistV
// Input: a vector with the two beam velocities (in absolute value), the first
//        one will be the negative velocity beam, the second the positive.
//        Booleans indicating if the user wants to: 1) save a .eps file with a
//        graphical representation of the potential; 2) compile that file to a
//        gif animation; 3) show immediately on screen
// Output: -
// Objectives:
//   - Assign a position to every particle (by uniform distribution) and a
//  velocity (by the distribution expressed by the TF1 pointer 'Fv'), using an
//  acception-rejection algorithm;
//   - Enable the possibility to visually show both the actual resulting
//  distribution points and the analytical function that describes it,
//  using ROOT resources.

void PIC::FdistV (std::vector<double> veloc, bool save_plot, bool show_plot)
{
  TRandom3 rgen(0);
  double x, y;
  Fv->SetParameters (veloc[0], veloc[1], M_PI);

  // Fv maximum point calculation: calling TF1 GetMaximum inside the considered
  // interval to get an approximation, for which 0.01 is added for possible
  // error covering when using this value for Acc.-Rej.
  
  double max = Fv->GetMaximum(-20, 20, 1e-6)+.01;
  
  for (int i = 0; i < Npart; i++)
    {
      // Making use of a random number generator function Uniform(0,1) between 0
      // and 1. This value is streched by a factor of L and moved xmin units so
      // that the possible positions generated are exactly the positions allowed
      // in our system.
      
      position[i] = L*rgen.Uniform(0,1) + xmin;
      
      // Acception-Rejection algorithm for sampling using a distribution.
      // By generating random points inside the domain x codomain rectangle
      // ([-20,20]x[0,max]), if one lands above the distribution graph it is
      // rejected, otherwise accepted and its abscissa is the velocity consi-
      // dered for the particle. Repeated until all particles have an assigned
      // velocity.
      
      do
	{
	  x = 40*rgen.Uniform(0,1)-20;
	  y = max*rgen.Uniform(0,1);
	}
      while(y > Fv->Eval(x));
      
      velocity[i] = x;
    }

  if (save_plot || show_plot)
    {
      if (show_plot && N_show_plot == 0)
	{
	  // New TApplication for immediate display of figures
	  TApplication *MyRootApp;
	  MyRootApp = new TApplication("PIC plots", NULL, NULL);
	  MyRootApp->SetReturnFromRun(true);
	}

      else if (show_plot && N_show_plot >0)
	{
	  gStyle->SetLabelSize(0.06,"Velocity");
	  gStyle->SetLabelSize(0.06,"No particles");
	}
      
      static int Nplots_VD = 0;
      TCanvas *c1 = new TCanvas("c1","c1", 600,500);
      TH1F *h_VD = new TH1F ("h_Fv", "h_fv", 800,-20, 20);
      
      for (int i = 0; i < Npart; i++)
	h_VD->Fill(velocity[i]);

      h_VD->SetTitle ("Velocity Distribution");
      h_VD->GetXaxis()->SetTitle("Velocity");
      h_VD->GetYaxis()->SetTitle("No particles");

      if (show_plot)
	gPad->DrawFrame(-20, 0, 20, max, "Velocity Distribution");
      
      h_VD->Draw();
      c1->Update();
      
      if (save_plot)
	{
	  string str = "L" + to_string((int)L) +"_VelocityDistribution" + to_string(Nplots_VD) + ".eps";
	  c1->SaveAs (str.c_str());
	}

       if (show_plot)
	{ 
	  gPad->WaitPrimitive();
	  gPad->Clear();
	  N_show_plot++;
	}
       
       Fv->SetTitle ("Analytical Velocity Distribution");
       Fv->Draw();
       c1->Update();

       if (save_plot)
	{
	  string str = "L" + to_string((int)L) +"_AnalyticalFv" + to_string(Nplots_VD) + ".eps";
	  c1->SaveAs (str.c_str());
	}

       if (show_plot)
	{ 
	  gPad->WaitPrimitive();
	  gPad->Clear();
	  N_show_plot++;
	}
      
      delete h_VD;
      delete c1;
      
      Nplots_VD++;
    }
}



// Function: PIC::Plot_Phase_Space
// Input: booleans indicating if the user wants to: 1) save a .eps file with a
//        graphical representation of the phase space; 2) compile that file to a
//        gif animation; 3) show immediately on screen
// Output: -
// Objectives:
//   - Enable the possibility to visually show the position and velocity
//  graphically using ROOT resources.

void PIC::Plot_Phase_Space (bool save_plot, bool animate_plot, bool show_plot)
{
  if (save_plot || animate_plot || show_plot)
    {
      if (show_plot && N_show_plot == 0)
	{
	  // New TApplication for immediate display of figures
	  TApplication *MyRootApp;
	  MyRootApp = new TApplication("PIC plots", NULL, NULL);
	  MyRootApp->SetReturnFromRun(true);
	}
      
      else if (show_plot && N_show_plot >0)
	{
	  gStyle->SetLabelSize(0.06,"Position");
	  gStyle->SetLabelSize(0.06,"Velocity");
	}
      
      static int Nplots_PS = 0;
      TCanvas *c1 = new TCanvas("c1","c1", 600,500);
      TGraph *g_PS = new TGraph (Npart);

      for (int i = 0; i<Npart; i++)
        g_PS->SetPoint (i,position[i],velocity[i]);

      char title[30];
      sprintf (title, "Phase Space (Time: %02.2lf)", current_time);
      g_PS->SetTitle (title);
      
      g_PS->GetXaxis()->SetRangeUser(xmin, xmax);
      g_PS->GetYaxis()->SetRangeUser(-20, 20);
      g_PS->GetXaxis()->SetTitle("Position");
      g_PS->GetYaxis()->SetTitle("Velocity");
      g_PS->SetMarkerSize (5);
      
      if (show_plot)
	gPad->DrawFrame(xmin, -20, xmax, 20, title);
      
      g_PS->Draw("AP");
      c1->Update();

      if (save_plot)
	{
	  string str = "L" + to_string((int)L) +"_PhaseSpace" + to_string(Nplots_PS) + ".eps";
	  c1->SaveAs (str.c_str());
	  Nplots_PS++;
	}

      if (animate_plot)
	{
	  string str = "L" + to_string((int)L) +"_PhaseSpaceFinal.gif+12";
	  c1->SaveAs (str.c_str());
	}

      if (show_plot)
	{ 
	  gPad->WaitPrimitive();
	  gPad->Clear();
	  N_show_plot++;
	}
      
      delete g_PS;
      delete c1;
    }
}



// Function: PIC::Density
// Input: booleans indicating if the user wants to: 1) save a .eps file with a
//        graphical representation of the density; 2) compile that file to a gif
//        animation; 3) show immediately on screen
// Output: -
// Objectives:
//   - Calculate the density at every grid point;
//   - Normalize that density using the relation n/n0 - 1;
//   -Enabling the possibility to visually show the resulting points using ROOT
//  resources.

void PIC::Density (bool save_plot, bool animate_plot, bool show_plot)
{
  int pos;
  
  // Vector clearance for overwriting
  for (int i = 0; i <= Ngrid; i++)
    density[i] = 0;
  
  for (int i = 0; i < Npart; i++)
    {
      // Calculation of the ordinal position of the grid point immediately to
      // the left of the particle in question
      //pos = (int) ((part[i][0]-xmin)/h);
      pos = (int) ((position[i]-xmin)/h);

      // Test made just to make sure the simulation doesn't blow up if, coinci-
      // dently, a particle lands exacty on xmax, as such would call the array
      // component grid[Ngrid+1], which does not exist
      if (pos == Ngrid)
      	density[0]+=1;

      if (pos == Ngrid - 1)
	{
	  density[pos] += (xmax - position[i]);
	  density[0] += (position[i] - grid[pos]);
	}
      
      else
	{
	  density[pos] += (grid[pos+1] - position[i]);
	  density[pos+1] += (position[i] - grid[pos]);
	}
    }
  density[Ngrid] = density[0];

  double N0hh = N0*h*h;
    
  //Normalizing the overall density of each point
  for (int i = 0; i <= Ngrid; i++)
    density[i] = density[i]/N0hh - 1;

  if (save_plot || animate_plot || show_plot)
    {
      if (show_plot && N_show_plot == 0)
	{
	  // New TApplication for immediate display of figures
	  TApplication *MyRootApp;
	  MyRootApp = new TApplication("PIC plots", NULL, NULL);
	  MyRootApp->SetReturnFromRun(true);
	}
      
      else if (show_plot && N_show_plot >0)
	{
	  gStyle->SetLabelSize(0.06,"Position");
	  gStyle->SetLabelSize(0.06,"Density (Normalized)");
	}
      
      static int Nplots_Dn = 0;
      TCanvas *c1 = new TCanvas("c1","c1", 600,500);
      TGraph *g_Dn = new TGraph (Ngrid+1, grid, density);

      char title[30];
      sprintf (title, "Density (Time: %02.2lf)", current_time);
      g_Dn->SetTitle (title);
      
      g_Dn->GetXaxis()->SetRangeUser(xmin, xmax);
      g_Dn->GetYaxis()->SetRangeUser(-.5, .5);
      g_Dn->GetXaxis()->SetTitle("Position");
      g_Dn->GetYaxis()->SetTitle("Density (Normalized)");
      g_Dn->SetMarkerSize (.3);
      g_Dn->SetMarkerStyle (8);

      if (show_plot)
	gPad->DrawFrame(xmin, -.5, xmax, .5, title);
      
      g_Dn->Draw("AP");
      c1->Update();

      if (save_plot)
	{
	  string str = "L" + to_string((int)L) +"_Density" + to_string(Nplots_Dn) + ".eps";
	  c1->SaveAs (str.c_str());
	  Nplots_Dn++;
	}

      if (animate_plot)
	{
	  string str = "L" + to_string((int)L) +"_DensityFinal.gif+12";
	  c1->SaveAs (str.c_str());
	}

      if (show_plot)
	{ 
	  gPad->WaitPrimitive();
	  gPad->Clear();
	  N_show_plot++;
	}
      
      delete g_Dn;
      delete c1;
    }
}



// Function: PIC::Poisson
// Input: booleans indicating if the user wants to: 1) save a .eps file with a
//        graphical representation of the potential; 2) compile that file to a
//        gif animation; 3) show immediately on screen
// Output: -
// Objectives:
//   - Use the discretization of the density and create a system of linear
//  linear equations in order to solve the ODE that establishes the relationship
//  between the normalized density and the electric potential;
//   - Solve the system using Thomas' Algorithm for tridiagonal equations and
//  fill the pointer 'potential' with the resulting values;
//   - Enabling the possibility to visually show the resulting points using ROOT
//  resources.

void PIC::Poisson (bool save_plot, bool animate_plot, bool show_plot)
{
  // phi''(x_i) = density (x_i)  =>
  // =>  phi(x_i-1)/h^2 - 2phi(x_i)/h^2 + phi(x_i+1)/^2 = density(x_i)
  //
  // Since phi(x_0) = phi (x_Ngrid) = 0, the first and last equations will be:
  //  -2phi(x_1)/h^2 + phi(x_2)/^2 = density(x_i)
  //   phi(x_Ngrid-2)/h^2 - 2phi(x_Ngrid-1)/h^2 = density(x_i)
  //
  // Therefore, it will be a system of Ngrid-1 equations, for Ngrid-1 variables.
  // Matricially, it can be described as Mtx*x = b, in which Mtx is a (Ngrid-1)x
  // x(Ngrid-1) tridiagonal matrix, with -2/h^2 along the main diagonal and 1
  // /h^2 along the 2 secondary diagonals. b is a vector of length Ngrid-1, for
  // which the component b_i is the density at the grid point x_i.

  // Definition of Mtx and b
  Vec UL(Ngrid-2, 1./(h*h));
  Vec D(Ngrid-1, -2./(h*h));
  
  FCmatrixBanded Mtx(Ngrid-1);
  Mtx[0] = UL;
  Mtx[1] = D;
  Mtx[2] = UL;

  Vec b(Ngrid-1);
  for (int i = 1; i < Ngrid; i++)
    b[i-1] = density[i];

  // Definition of an EqSolver object to use Thomas algorithm for tridiagonal
  // systems
  
  EqSolver Pot_Calc(Mtx, b);
  Vec Pot = Pot_Calc.TridiagonalSolver();

  for (int i = 1; i < Ngrid; i++)
    potential[i] = Pot[i-1];

  potential[0] = 0;
  potential[Ngrid] = 0;

  if (save_plot || animate_plot || show_plot)
    {
      if (show_plot && N_show_plot == 0)
	{
	  // New TApplication for immediate display of figures
	  TApplication *MyRootApp;
	  MyRootApp = new TApplication("PIC plots", NULL, NULL);
	  MyRootApp->SetReturnFromRun(true);
	}
      
      else if (show_plot && N_show_plot >0)
	{
	  gStyle->SetLabelSize(0.06,"Position");
	  gStyle->SetLabelSize(0.06,"Potential");
	}
      
      static int Nplots_Pt = 0;
      TCanvas *c1 = new TCanvas("c1","c1", 600,500);
      TGraph *g_Pt = new TGraph (Ngrid+1, grid, potential);

      char title[30];
      sprintf (title, "Potential (Time: %02.2lf)", current_time);
      g_Pt->SetTitle (title);
 
      g_Pt->GetXaxis()->SetRangeUser(xmin, xmax);
      g_Pt->GetXaxis()->SetTitle("Position");
      g_Pt->GetYaxis()->SetTitle("Potential");
      g_Pt->SetMarkerSize (.3);
      g_Pt->SetMarkerStyle (8);

      if (show_plot)
	gPad->DrawFrame(xmin, -.5, xmax, .5, title);
      
      g_Pt->Draw("AP");
      c1->Update();

      if (save_plot)
	{
	  string str = "L" + to_string((int)L) +"_Potential" + to_string(Nplots_Pt) + ".eps";
	  c1->SaveAs (str.c_str());
	  Nplots_Pt++;
	}

      if (animate_plot)
	{
	  string str = "L" + to_string((int)L) +"_PotentialFinal.gif+12";
	  c1->SaveAs (str.c_str());
	}

      if (show_plot)
	{ 
	  gPad->WaitPrimitive();
	  gPad->Clear();
	  N_show_plot++;
	}
      
      delete g_Pt;
      delete c1;
    }
}



// Function: PIC::TimeStep
// Input: time step for numerical solution of the differential equation
// Output: -
// Objectives:
//   - Call a Spline3Interpolator object to calculate the derivative of a cubic
//  spline interpolation of the potential points at every particle position;
//   - Use that derivative (the electric field) and feed it to the ODE in
//  question;
//   - Advance dt units in time, updating every point's position and velocity.

void PIC::TimeStep (double dt)
{
  ODEsolver advancer(ODE_pos);

  // Auxiliary points, created outside the main cycle due to efficiency issues
  ODEpoint aux;
  ODEpoint p(current_time, vector<double>(2));
  
  // Creating a Spline3Interpolator class object for interpolation of the
  // potential function.
  Spline3Interpolator E_calc (Ngrid+1, grid, potential);

  // Another variable which is redundant but created to prevent doing the same
  // calculation unnecessary times inside the cycle
  double next_time = current_time+dt;
  
  for (int i = 0; i<Npart; i++)
    {
      // Setting the corresponding electric field for each particle (par. [3]).
      // First 3 parameters are not relevant, given they will be accordingly
      // modified inside ODEsolver class functions, hence set to 0 here.
      
      advancer.Get_Formula()[1].SetParameters (0, 0, 0, -E_calc.Derivative (position[i]));

      p[0] = position[i];
      p[1] = velocity[i];

      // Solving the ODE in question for only one step, updating each point
      // stored in the array
      
      aux = (advancer.RK4solver(p, current_time, next_time, dt))[1];

      position[i] = aux[0];
      velocity[i] = aux[1];

      // Boundary conditions, if a particle goes beyond any of the established
      // bounds (xmin or xmax), the simulation is set to place it entering the
      // opposite end of the system (periodic system, just like if set inside a
      // torus)
      
      if(position[i] >= xmax)  
        position[i] -= L;

      if(position[i] < xmin)
        position[i] += L;
    }
  
  // Updating the current internal time
  current_time+=dt;
}


// NOTE: Spline3Interpolator was updated with the following function:
// 
// double Spline3Interpolator::Derivative(double xval)
// {
//   if (!K_is_set)
//     SetCurvatureLines();
//   
//   int pos;
//   for (pos = 0; xval > x[pos]; pos++);
//   pos--;
//   if (xval > x[N-1])
//     pos = N-2;
//
//   double xdif = x[pos] - x[pos+1];
//   double res =
//     (K[pos]/6) * (3*(pow(xval - x[pos+1], 2)/xdif) - xdif) -
//     (K[pos+1]/6) * (3*(pow(xval - x[pos], 2)/xdif) - xdif) +
//     ((y[pos] - y[pos+1]) / xdif);
// 
//   return res;
// }
//
//   It is extremely similar to the original function created for regular inter-
// polation: after calculating all the coefficients K (if not set previously),
// an int 'pos' is created, representing the ordinal position in the array of
// the array point immediately to the left of the abscissa xval. With that
// value, it is possible to know which spline segment holds true for that point.
//   Then, a variable res is created, in which the derivative (analytically
// calculated from derivating the original interpolating function between two of
// all points given) is evaluated in xval. res is returned.
