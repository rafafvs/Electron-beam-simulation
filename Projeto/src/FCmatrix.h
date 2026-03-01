#ifndef H_FCMATRIX_H
#define H_FCMATRIX_H

#include "vec.h"
#include <vector>
#include <string>

using namespace std;

/* Classe FCmatrix
 * Classe base para armazenamento de valores matriciais e de métodos de operação
 * sobre as mesmas.
 */

class FCmatrix {
 public:
  // Construtores
  FCmatrix();
  FCmatrix(double**, int, int);
  FCmatrix(double*, int, int);
  FCmatrix(int, int);
  FCmatrix(vector<Vec>);
  virtual ~FCmatrix (); //Destrutor

  // Métodos de obtenção de dimensões e elementos da matriz (Virtuais)
  virtual Vec& operator[] (int) = 0;
  virtual int Get_nRows() const = 0;
  virtual int Get_nCols() const = 0;
  virtual Vec GetRow(int) const = 0;
  virtual Vec GetCol(int) const = 0;
  virtual Vec GetDiagonal(int) const = 0;
  string GetName() const;

  virtual double Determinant() const = 0; // Cálculo do determinante
  virtual int GetRowMax(int i=0) const = 0; 
  virtual int GetColMax(int j=0) const = 0;
  virtual void Print() const; // Escrita dos valores

 protected:
  vector<Vec> M; // Vector de vecs para guardar os valores numéricos da matriz
  string classname; // Identifier da classe derivada
};
#endif

