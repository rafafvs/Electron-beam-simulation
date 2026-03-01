#ifndef H_FCMATRIXBANDED_H
#define H_FCMATRIXBANDED_H

#include "FCmatrixFull.h"

/* Classe FCmatrixBanded
 * Classe derivada de FCmatrix que armazena matrizes tridiagonais, para ocorrer
 * a aplicação de métodos especificos mais eficientes computacionalmente e na
 * ocupação de memória 
 */

class FCmatrixBanded : public FCmatrix {
 private:
  bool check_comp (const FCmatrix &, const char*) const;
  double det (int) const;
 public:
  //Construtores
  FCmatrixBanded();
  FCmatrixBanded(double**, int);
  FCmatrixBanded(double*, int);
  FCmatrixBanded(int); 
  FCmatrixBanded(vector<Vec>);
  FCmatrixBanded(const FCmatrixBanded&); //Copy constructor
  ~FCmatrixBanded(); // Destrutor

  // Operadores
  FCmatrixBanded operator=(const FCmatrix &); 
  FCmatrixBanded operator+(const FCmatrix &) const; 
  FCmatrixBanded operator-(const FCmatrix &) const; 
  FCmatrixFull operator*(const FCmatrix &) const;
  FCmatrixBanded operator*(double) const;
  friend FCmatrixBanded operator*(double, FCmatrixBanded &);
  Vec operator*(const Vec &) const; 
  Vec& operator[](int);
  FCmatrixBanded Trans(); // Transposição da matriz
 
  int Get_nRows() const;
  int Get_nCols() const;

  double Determinant() const;
  int GetRowMax(int i=0) const;
  int GetColMax(int j=0) const;
  Vec GetRow(int) const;
  Vec GetCol(int) const;
  Vec GetDiagonal(int) const; // Retorna um Vec com os valores de uma diagonal
                              // (i=0 => L; i=1 => D; i=2 => U)

  void Print() const;
};
#endif
