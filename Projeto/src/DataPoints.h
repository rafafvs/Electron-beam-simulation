#ifndef H_DataPoints_H
#define H_DataPoints_H

#include <string>
using namespace std;

// Classe DataPoints, com a função de possibilitar o armazenamento 
// de um conjunto de pontos e o seu plot

class DataPoints {
 public:
  DataPoints(); // Default constructor
  DataPoints(int, double*, double*); // Construtor de fornecimento de
                                     // dos arrays de pontos
  virtual ~DataPoints();

  virtual double Interpolate(double x) {return 0.;}
  virtual void Draw(); 
  virtual void Print(string FILE="");
 protected:
  int N; // number of data points
  double *x, *y; // arrays
  static int Nplots;
};

#endif
