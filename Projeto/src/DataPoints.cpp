#include "DataPoints.h"
#include "TGraph.h"
#include "TApplication.h"
#include "TCanvas.h"
#include <cstdio>

int DataPoints::Nplots=0;

DataPoints::DataPoints() {
  N = 0;
  x = NULL;
  y = NULL;
}

DataPoints::DataPoints(int fN, double* fx, double* fy) : N(fN) {
  x = new double[N];
  y = new double[N];
  for (int i=0; i<N; i++) {
    x[i] = fx[i];
    y[i] = fy[i];
    //printf("[Datapoints] x=%f, y=%f \n", x[i], y[i]);  
  }


}

DataPoints::~DataPoints() {
  delete [] x;
  delete [] y;
}

void DataPoints::Draw() {
  TGraph *g = new TGraph(N,x,y);
  g->SetMarkerStyle(20);
  g->SetMarkerColor(kRed);
  g->SetMarkerSize(2.5);
  if (Nplots == 0)
    {
      //Criação de uma TApplication para visualização imediata dos plots feitos
      TApplication * MyRootApp;
      MyRootApp = new TApplication("Data points", NULL, NULL);
      MyRootApp->SetReturnFromRun(true);
    }
  TCanvas *c0 = new TCanvas("c0","c0",600,500);
  g->Draw("PA");
  c0->Update();
  gPad->WaitPrimitive();
  delete g;
  Nplots++;
}

void DataPoints::Print(string FILE) {
  
  printf("[Datapoints::Print]: ");
  for (int i=0; i<N; i++) {
    printf("[Datapoints] (x=%f, y=%f) ", x[i], y[i]);  
  }
  printf("\n");
  printf("FILE: %s\n", FILE.c_str());
}
