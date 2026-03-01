#ifndef H_EQSOLVER_H
#define H_EQSOLVER_H
#include "FCmatrixBanded.h"	
using namespace std;

class EqSolver {	
 public:	
  EqSolver();	
  EqSolver(const FCmatrixFull&, const Vec&);
  EqSolver(const FCmatrixBanded&, const Vec&);
  
  void SetConstants(const Vec&);	
  void SetMatrix(const FCmatrixFull&);	
  void SetMatrix(const FCmatrixBanded&);	
  Vec GaussEliminationSolver();	
  Vec LUdecompositionSolver();	
  Vec TridiagonalSolver();	
  Vec JacobiSolver(const Vec&, double tol=1.E-6);

 private:	
  void GaussElimination(FCmatrixFull&, Vec&);	
  void LUdecomposition(FCmatrixFull&);	
  void TridiagonalThomas(FCmatrixBanded&, Vec&);	
  FCmatrixFull M;
  FCmatrixBanded Band;
  Vec b;
  bool isSolved;	
  bool isLUSolved;	
  bool isMatrix;	
  bool isBand;	
  bool isB;
};
#endif
