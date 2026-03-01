#include "Spline3Interpolator.h"
#include "EqSolver.h"
#include "TGraph.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TApplication.h"
#include <cstdio>

using namespace std;

Spline3Interpolator::Spline3Interpolator(int fN, double *fx, double *fy, TF1* fF0) : DataPoints(fN, fx, fy)
{
  F0=fF0;
  K = new double[N];
  K_is_set = false;
  
  FInterpolator = new TF1("FInterpolator", this, &Spline3Interpolator::fInterpolator, x[0]-0.01,x[N-1]+0.01, 0);
}

Spline3Interpolator::~Spline3Interpolator()
{
  delete[] K;
}

void Spline3Interpolator::SetCurvatureLines()
{
  FCmatrixBanded A(N-2);
  Vec b(N-2);

  K[0] = 0;
  K[N-1] = 0;

  //Construção da matriz A e do vetor b de obtenção dos valores Ki, pelo sistema
  // A*K = b
  
  for (int i = 0; i < N-2; i++)
    {
      A[1][i] = 2 * (x[i] - x[i+2]);

      b[i] = 6 * (((y[i] -y[i+1])/(x[i] - x[i+1])) - ((y[i+1] -y[i+2])/(x[i+1] - x[i+2])));
      
      if (i == N-3)
	continue;
      
      A[0][i] = x[i+1] - x[i+2];
      A[2][i] = x[i+1] - x[i+2];
    }
  
  b[0] -= K[0] * (x[0] - x[1]);
  b[N-3] -= K[N-1] * (x[N-2] - x[N-1]);
  EqSolver Eq (A, b);
  Vec res = Eq.TridiagonalSolver();
  for (int i = 1; i < N-1; i++)
    K[i] = res[i-1];

  //Variável booleana para evitar o cálculo dos coeficientes a cada chamada da
  // função Interpolate - os Ki são iguais para o mesmo conjunto de pontos.
  K_is_set = true;
}

double Spline3Interpolator::Interpolate(double xval)
{

  if (!K_is_set)
    SetCurvatureLines();
  
  int pos;
  for (pos = 0; xval > x[pos]; pos++);
  pos--;
  if (xval > x[N-1])
    pos = N-2;
  double xdif = x[pos] - x[pos+1]; // Dada a frequente utilização deste valor é calculado previamente para otimizar o número de operações necessárias
  double res =
    (K[pos]/6) * ((pow(xval - x[pos+1], 3)/xdif) - (xval - x[pos+1]) * xdif) -
    (K[pos+1]/6) * ((pow(xval - x[pos], 3)/xdif) - (xval - x[pos]) * xdif) +
    ((y[pos] * (xval - x[pos+1]) - y[pos+1] * (xval - x[pos])) / xdif);

   
  return res;
}

double Spline3Interpolator::Derivative(double xval)
{
  if (!K_is_set)
    SetCurvatureLines();
  
  int pos;
  for (pos = 0; xval > x[pos]; pos++);
  pos--;
  if (xval > x[N-1])
    pos = N-2;

  double xdif = x[pos] - x[pos+1]; // Dada a frequente utilização deste valor é calculado previamente para otimizar o número de operações necessárias
  double res =
    (K[pos]/6) * (3*(pow(xval - x[pos+1], 2)/xdif) - xdif) -
    (K[pos+1]/6) * (3*(pow(xval - x[pos], 2)/xdif) - xdif) +
    ((y[pos] - y[pos+1]) / xdif);
 
  return res;
}

void Spline3Interpolator::Draw()
{
  if (Nplots == 0)
    {
      //Criação de uma TApplication para visualização imediata dos plots feitos
      TApplication * MyRootApp;
      MyRootApp = new TApplication("Data points", NULL, NULL);
      MyRootApp->SetReturnFromRun(true);
    }
  
  TCanvas *c2 = new TCanvas("c1","c1", 600,500);

  gPad->Clear();
  gStyle->SetLabelSize(0.06,"X");
  gStyle->SetLabelSize(0.06,"Y");
  TGraph *g = new TGraph(N,x,y);
  g->SetMarkerStyle(20);
  g->SetMarkerColor(kGreen);
  g->SetMarkerSize(2.5);

  FInterpolator->SetLineColor(kRed);
  FInterpolator->SetLineWidth(4);
  FInterpolator->SetTitle("Cubic Spline");
  if (F0 != NULL)
    {
      // Para ter como opção o desenho do gráfico real de onde se retirou o
      // conjunto de pontos.
      F0->SetLineColor(kBlue);
      F0->SetLineWidth(4);
      F0->SetLineStyle(2);
    }
  gPad->DrawFrame(FInterpolator->GetXmin(), FInterpolator->GetMinimum(), 
                  FInterpolator->GetXmax(), FInterpolator->GetMaximum(), FInterpolator->GetTitle()); 
  g->Draw("PSAME");
  FInterpolator->Draw("SAME");
  if (F0 != NULL)
    F0->Draw("SAME");

  c2->Update();
  c2->SaveAs("plot_Spline3.eps");
  gPad->WaitPrimitive();
  delete g;
  delete c2;
  Nplots++;
}

void Spline3Interpolator::SetFunction(TF1* f)
{
  F0 = f;
}

void Spline3Interpolator::Print(string FILE)
{}


