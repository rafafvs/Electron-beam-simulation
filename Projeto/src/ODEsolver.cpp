#include "ODEsolver.h"
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TAxis.h"
#include "TCanvas.h"
#include "TLegend.h"
#include <iostream>

using namespace std;

ODEsolver::ODEsolver(vector<TFormula> Form)
{
  F = Form;
}

ODEsolver::~ODEsolver()
{
}

void ODEsolver::SetODEfunc (vector<TFormula> Form)
{
  F.clear();
  F = Form;
}



// EULER METHOD

vector<ODEpoint> ODEsolver::Eulersolver(const ODEpoint& P0, double xmin, double xmax, double h_step)
{
  vector<ODEpoint> res;
  ODEpoint sol = P0;
  // T da inicial ou xmin ???
  for (double t = sol.Get_Time(); t <= xmax; t += h_step)
    {
      res.push_back (sol);
      sol = EULER_iterator (sol, h_step);
    }
  return res;
}

ODEpoint ODEsolver::EULER_iterator (const ODEpoint& p, double step)
{
  int N = p.GetNdim();
  double *arg = p.Get_VarTime();
  double *pnt = p.Get_Var_ptr();
  double t_current = arg[0];

  for (int i = 0; i < N; i++)
    pnt[i] = pnt[i] + step*F[i].EvalPar(arg);

  ODEpoint next(t_current+step, pnt, N);

  delete[] arg;
  delete[] pnt;
  return next;
}



// HEUN METHOD

vector<ODEpoint> ODEsolver::Heun (const ODEpoint& P0, double xmin, double xmax, double h_step)
{
  vector<ODEpoint> res;
  
  ODEpoint sol = P0;
  // T da inicial ou xmin ???
  for (double t = sol.Get_Time(); t <= xmax; t += h_step)
    {
      res.push_back (sol);
      sol = Heun_iterator (sol, h_step);
    }
  return res;
}

ODEpoint ODEsolver::Heun_iterator (const ODEpoint& p, double step)
{
  int N = p.GetNdim();
  double K1[N], K2[N];
  double *arg = p.Get_VarTime();
  double *pnt = p.Get_Var_ptr();
  double t_current = arg[0];

  for (int i = 0; i < N; i++)
    K1[i] = step*F[i].EvalPar(arg);

  arg[0] = t_current + step;
  for (int i = 0; i < N; i++)
    arg[i+1] = pnt[i] + K1[i];

  for (int i = 0; i < N; i++)
    K2[i] = step*F[i].EvalPar(arg);
  
  for (int i = 0; i<N; i++)
    pnt[i] = pnt[i] + (K1[i] + K2[i])*.5;

  ODEpoint next(t_current+step, pnt, N);

  delete[] arg;
  delete[] pnt;
  return next;
}


// RUNGE_KUTTA 2

vector<ODEpoint> ODEsolver::RK2solver (const ODEpoint& P0, double xmin, double xmax, double h_step)
{
  vector<ODEpoint> res;
  
  ODEpoint sol = P0;
  // T da inicial ou xmin ???
  for (double t = sol.Get_Time(); t <= xmax; t += h_step)
    {
      res.push_back (sol);
      sol = RK2_iterator (sol, h_step);
    }
  return res;
}

ODEpoint ODEsolver::RK2_iterator (const ODEpoint& p, double step)
{
  int N = p.GetNdim();
  double K1[N], K2[N];
  double *arg = p.Get_VarTime();
  double *pnt = p.Get_Var_ptr();
  double t_current = arg[0];

  for (int i = 0; i < N; i++)
    K1[i] = step*F[i].EvalPar(arg);

  arg[0] = t_current + step/2;
  for (int i = 0; i < N; i++)
    arg[i+1] = pnt[i] + K1[i]/2;

  for (int i = 0; i < N; i++)
    K2[i] = step*F[i].EvalPar(arg);
  
  for (int i = 0; i<N; i++)
    pnt[i] = pnt[i] + K2[i];

  ODEpoint next(t_current+step, pnt, N);

  delete[] arg;
  delete[] pnt;
  return next;
}



// RUNGE-KUTTA 4

vector<ODEpoint> ODEsolver::RK4solver (const ODEpoint& P0, double xmin, double xmax, double h_step)
{
  vector<ODEpoint> res;
  ODEpoint sol = P0;
  
  // T da inicial ou xmin ???
  
  for (double t = sol.Get_Time(); t <= xmax; t += h_step)
    {
      res.push_back (sol);
      sol = RK4_iterator (sol, h_step);
    }
  return res;
}

ODEpoint ODEsolver::RK4_iterator (const ODEpoint& p, double step)
{
  int N = p.GetNdim();
  double K1[N], K2[N], K3[N], K4[N];
  double *arg = p.Get_VarTime();
  double *pnt = p.Get_Var_ptr();
  double t_current = arg[0];

  for (int i = 0; i < N; i++)
    K1[i] = step*F[i].EvalPar(arg);

  arg[0] = t_current + step/2;
  for (int i = 0; i < N; i++)
    arg[i+1] = pnt[i] + K1[i]/2;

  for (int i = 0; i < N; i++)
    K2[i] = step*F[i].EvalPar(arg);

  arg[0] = t_current + step/2;
  for (int i = 0; i < N; i++)
    arg[i+1] = pnt[i] + K2[i]/2;

  for (int i = 0; i < N; i++)
    K3[i] = step*F[i].EvalPar(arg);

  arg[0] = t_current + step;
  for (int i = 0; i < N; i++)
    arg[i+1] = pnt[i] + K3[i];

  for (int i = 0; i < N; i++)
    K4[i] = step*F[i].EvalPar(arg);
  
  for (int i = 0; i<N; i++)
    pnt[i] = pnt[i] + (K1[i] + K2[i]*2 + K3[i]*2 + K4[i])/6;

  ODEpoint next(t_current+step, pnt, N);

  delete[] arg;
  delete[] pnt;
  return next;
}

void ODEsolver::Draw (vector<ODEpoint> sol, string title)
{
  static char Np[2] = "0";
  int dim = sol[0].GetNdim();
  int Nsamp = sol.size();
  TCanvas *c1 = new TCanvas(Np, title.c_str(), 400, 400);
  TGraph* gr[dim];
  TMultiGraph *mg = new TMultiGraph();
  
  for (int i = 0; i < dim; i++)
    {
      gr[i] = new TGraph(Nsamp);
      gr[i]->SetLineColor(1+i);
    }

  for (int i = 0; i < Nsamp; i++)
    for (int j = 0; j < dim; j++)
      gr[j]->SetPoint (i, sol[i].Get_Time(), sol[i][j]);

  for (int i = 0; i < dim; i++)
    mg->Add (gr[i]);

  mg->SetTitle (title.c_str());
  mg->GetXaxis()->SetRangeUser(2*sol[0].Get_Time()-sol[1].Get_Time(), 2*sol[Nsamp-1].Get_Time() - sol[Nsamp-2].Get_Time());
  mg->Draw ("AL");

  char x[3] = "x1";
  TLegend *leg = new TLegend (.1, .8, .2, .9);
  for (int i = 0; i < dim; i++)
    {
      leg->AddEntry (gr[i], x, "l");
      x[1]++;
    }

  leg->Draw();
  
  c1->Update();
  c1->SaveAs ((title + ".eps").c_str());

  Np[0]++;
}
