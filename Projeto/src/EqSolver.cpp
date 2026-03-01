#include "EqSolver.h"
#include <iostream>
#include <cmath>

EqSolver::EqSolver ()
{
  isSolved = false;
  isLUSolved = false;	
  isMatrix = false;	
  isBand = false;	
  isB = false;
}

EqSolver::EqSolver(const FCmatrixFull& M1, const Vec& b1)
{
  M = M1;
  b = b1;

  isSolved = false;
  isLUSolved = false;	
  isMatrix = true;	
  isBand = false;	
  isB = true;
}

EqSolver::EqSolver(const FCmatrixBanded& M1, const Vec& b1)
{
  Band = M1;
  b = b1;

  isSolved = false;
  isLUSolved = false;	
  isMatrix = false;	
  isBand = true;	
  isB = true;
}

void EqSolver::SetConstants (const Vec &b1)
{
  b = b1;
  isB = true;
  isSolved = false;
  isLUSolved = false;
}

void EqSolver::SetMatrix (const FCmatrixFull &M1)
{
  if (isBand == true)
    {
      cout << "Banded matrix already set in the EqSolver object. To set a Full Matrix create a new empty object." << endl;
    }
  else
    {
      M = M1;
      isMatrix = true;
      isBand = false;
      isSolved = false;
      isLUSolved = false;
    }
}

void EqSolver::SetMatrix (const FCmatrixBanded &M1)
{
  if (isMatrix == true)
    {
      cout << "Full matrix already set in the EqSolver object. To set a Banded Matrix create a new empty object." << endl;
    }
  else
    {
      M = M1;
      isMatrix = false;
      isBand = true;
      isSolved = false;
      isLUSolved = false;
    }
}

Vec EqSolver::GaussEliminationSolver ()
{
  if (isMatrix == true && isB == true)
    {
      int N = M.Get_nRows();
      GaussElimination (M, b);

      for (int i = N-1; i >= 0; i--)
	{
	  if (M[i][i] == 0)
	    {
	      cout << "Undeterminate system" << endl;
	      break;
	    }
      
	  b[i] = b[i]/M[i][i];
	  M[i] = M[i] * (1/M[i][i]);
	  for (int j = 0; j < i; j++)
	    { 
	      b[j] -= b[i] * M[j][i];
	      M[j] -= M[i] * M[j][i];
	    }
	}
  
      isSolved = true;
    }
  else
    cout << "No matrix and/or vector of constants for Gauss Elimination" << endl;
  
  return b;
}

Vec EqSolver::LUdecompositionSolver ()
{
  int N = M.Get_nRows();
  
  if (isLUSolved == false)
    {
      LUdecomposition (M);
      isLUSolved = true;
    }
  
  for (int i1 = 0; i1 < N-1; i1++)
    {
      for (int i2 = i1 + 1; i2 < N; i2++)
	b[i2] -= b[i1] * M[i2][i1];
    }

  for (int i1 = N-1; i1 >= 0; i1--)
    for (int i2 = 0; i2 < i1; i2++)
      b[i2] -= b[i1] * (M[i2][i1]/M[i1][i1]);

  for (int i1 = 0; i1 < N; i1++)
    b[i1] = b[i1]/M[i1][i1];
  
  return b;
}

Vec EqSolver::TridiagonalSolver()
{
  int N = Band.Get_nRows();
  TridiagonalThomas (Band, b);
  
  for (int i = N-2; i >= 0; i--)
    {
      b[i] -= b[i+1]*Band[2][i];
      Band[2][i] = 0;
    }
  isSolved = true;
  return b;
}

Vec EqSolver::JacobiSolver (const Vec &i0, double tol)
{
  int N = M.Get_nRows ();
  FCmatrixFull D(N,N);
  FCmatrixFull UL(N,N);

  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++)
      {
	if (i == j)
	  D[i][j] = 1/M[i][j];
	else
	  UL[i][j] = M[i][j];
      }

  FCmatrixFull CJ =(D * UL)* -1.;
  
  Vec d = D * b;
  Vec result(i0);
  Vec prevresult;
  double error = 0;
  double preverror = 0;
  
  for (int i = 0; 1; i++)
    {
      prevresult = result; 
      result = CJ*result + d;
      
      preverror = error;
      error = sqrt ((prevresult-result).dot(prevresult-result));
      
      if (tol > error) 
	break;
      
      else if (i > 500 || (i > 1 && error > preverror))
	{
	  cout << "does not converge for this system" << endl;
	  result.SetEntries (0, NULL);
	  break;
	}
    }
  
  return result;
}

void EqSolver::GaussElimination (FCmatrixFull &M1, Vec &v1)
{
  int colmax;
  int N = M1.Get_nRows();
  for (int i = 0; i < N; i++)
    {
      colmax = M1.GetColMax(i);
      if (colmax != i)
	{
	  M1.swapRows (i, colmax);
	  v1.swap (i, colmax);
	}

      if (M[i][i] == 0)
	{
	  break;
	}
      
      for (int j = i; j < N; j++)
	if (j != i)
	  {
	    v1[j] -= v1[i] * (M1[j][i]/M1[i][i]);
	    M1[j] -= M1[i] * (M1[j][i]/M1[i][i]);
	  }
    }
}

void EqSolver::LUdecomposition (FCmatrixFull &M1)
{
  int N = M1.Get_nRows();
  FCmatrixFull LU (N, N);
  int colmax;
  double sum = 0;

  for (int i = 0; i<N; i++)
    {
      colmax = M1.GetColMax(i);
      if (colmax != i)
	{
	  M1.swapRows(i, colmax);
	  b.swap (i, colmax);
	}
    }

  for (int i1 = 0; i1 < N; i1++)
    {
      for (int i2 = i1; i2 < N; i2++)
	{
	  for (int i3 = 0; i3 < i1; i3++)
	      sum += (LU[i1][i3] * LU[i3][i2]);
	  
	  LU[i1][i2] = M1[i1][i2] - sum;
	  
	  sum = 0;
	}

      for (int i2 = i1 + 1; i2 < N; i2++)
	{
	  for (int i3 = 0; i3 < i1; i3++)
	    sum += (LU[i2][i3] * LU[i3][i1]);
	  
	  LU[i2][i1] = (M1[i2][i1] - sum) / LU[i1][i1];
	  
	  sum = 0;
	}
    }
  M1 = LU;
}

void EqSolver::TridiagonalThomas(FCmatrixBanded& M1, Vec& v1)
{
  int N = M1.Get_nRows();
  FCmatrixBanded Mres(N);
  Vec Vres (N);
  
  for (int i = 0; i < N; i++)
    {
      if (i == 0)
	{
	  Mres[2][0] = M1[2][0] / M1[1][0];
	  Vres[0] = b[0] / M1[1][0];
	}
      else
	{
	  if (i != N-1)
	    Mres[2][i] = M1[2][i] / (M1[1][i] - Mres[2][i-1] * M1[0][i-1]);
	  Vres[i] = (b[i] - Vres[i-1]*M1[0][i-1]) / (M1[1][i] - Mres[2][i-1] * M1[0][i-1]);
	}
      Mres[1][i] = 1;
    }
  
  Band = Mres;
  b = Vres;
}
