#ifndef H_FCMATRIXFULL_H
#define H_FCMATRIXFULL_H

#include "FCmatrix.h"

/* Classe FCmatrixFull
 * Classe derivada de FCmatrix que armazena matrizes inteiras sem restrições de
 * tipo
 */

class FCmatrixFull : public FCmatrix {
 private:
  // Método de teste de compatibilidade para operações sobre matrizes
  bool check_comp (const FCmatrix &, const char*) const;
 public:
  // Construtores
  FCmatrixFull();
  FCmatrixFull(double**, int, int);
  FCmatrixFull(double*, int, int);
  FCmatrixFull(int, int);
  FCmatrixFull(vector<Vec>);
  FCmatrixFull(const FCmatrixFull&); //Copy constructor
  ~FCmatrixFull(); // Destrutor

  // Operadores
  FCmatrixFull operator=(const FCmatrix &); 
  FCmatrixFull operator+(const FCmatrix &) const;
  FCmatrixFull operator-(const FCmatrix &) const;
  FCmatrixFull operator*(const FCmatrix &) const;
  FCmatrixFull operator*(double lambda) const;
  friend FCmatrixFull operator*(double, FCmatrixFull &);
  Vec operator*(const Vec &) const;
  Vec& operator[](int);
  FCmatrixFull Trans(); // Função de transposição

  // Métodos de obtenção de dimensões ou elementos da matriz
  int Get_nRows() const;
  int Get_nCols() const;
  double Determinant() const;
  int GetRowMax(int i=0) const;
  int GetColMax(int j=0) const;
  Vec GetRow(int) const;
  Vec GetCol(int) const;
  Vec GetDiagonal(int) const; // "Dummy declaration", dada ser apenas feita pela
                              // virtualização desta função em FCmatrix.

  void swapRows(int,int); // Troca de linhas

  void Print() const; // Escrita dos valores
};

#endif
