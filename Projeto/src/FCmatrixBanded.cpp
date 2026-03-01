#include "FCmatrixBanded.h"
#include <iostream>
#include <cstring>
#include <cmath>
using namespace std;

bool FCmatrixBanded::check_comp (const FCmatrix &m2, const char* function) const
{
  if (Get_nRows() == m2.Get_nRows())
    return true;
  
  else
    {
      if (strcmp (function, "FCmatrixBanded FCmatrixBanded::operator=(const FCmatrixBanded&)") != 0)
	cout << "ERROR: Operating on matrices of different dimensions on calling " << function << ". Result may be corrupted." << endl;
      return false;
    }
}

FCmatrixBanded :: FCmatrixBanded() : FCmatrix()
{
  classname = "FCmatrixBanded";
}

FCmatrixBanded :: ~FCmatrixBanded() {}

FCmatrixBanded :: FCmatrixBanded (double** fM, int fn) : FCmatrix()
{
  Vec D (fn);
  Vec U (fn - 1);
  Vec L (fn - 1);
  
  for(int i = 0; i < fn; i++)
    {
      D[i] = fM[i][i];

      if (i != fn-1)
	{
	  U[i] = fM[i][i+1];
	  L[i] = fM[i+1][i];
	}
      
    }
  
  M.push_back (L);
  M.push_back (D);
  M.push_back (U);
  
  classname = "FCmatrixBanded";
}

FCmatrixBanded :: FCmatrixBanded(double* fM, int fn) : FCmatrix()
{
  Vec D (fn);
  Vec U (fn - 1);
  Vec L (fn - 1);
  
  for(int i = 0; i < fn; i++)
    {
      D[i] = fM[i + i*fn];

      if (i != fn-1)
	{
	  U[i] = fM[i+1 + i*fn];
	  L[i] = fM[i + (i+1)*fn];
	}
      
    }
  
  M.push_back (L);
  M.push_back (D);
  M.push_back (U);
  
  classname = "FCmatrixBanded";
  classname = "FCmatrixBanded";
}

FCmatrixBanded :: FCmatrixBanded(int fn) : FCmatrix()
{
  Vec D(fn);
  Vec L(fn - 1);
  Vec U(fn - 1);

  M.push_back (L);
  M.push_back (D);
  M.push_back (U);
    
  classname = "FCmatrixBanded";
}


FCmatrixBanded :: FCmatrixBanded(vector<Vec> v1) : FCmatrix()
{
  int fn = v1.size();
  Vec D (fn);
  Vec U (fn - 1);
  Vec L (fn - 1);
  
  for(int i = 0; i < fn; i++)
    {
      D[i] = v1[i][i];

      if (i != fn-1)
	{
	  U[i] = v1[i][i+1];
	  L[i] = v1[i+1][i];
	}
      
    }
  
  M.push_back (L);
  M.push_back (D);
  M.push_back (U);

  classname = "FCmatrixBanded";
}

FCmatrixBanded::FCmatrixBanded (const FCmatrixBanded &Mtx) : FCmatrix()
{
  if(Mtx.GetName()=="FCmatrixBanded")
    {
      for(int i = 0; i < 3 ; i++)
	M.push_back (Mtx.GetDiagonal(i));

      classname = "FCmatrixBanded";
    } 
}

FCmatrixBanded FCmatrixBanded :: operator=(const FCmatrix &m)
{
  if(m.GetName()=="FCmatrixBanded")
    { 
      if(this != &m)
        {
	  if(check_comp (m,__PRETTY_FUNCTION__))
            {
	      for(int i = 0; i < 3; i++)
		M[i] = m.GetDiagonal(i);
            }
	  else
            {
	      M.clear();
	      for(int i = 0 ; i < 3; i++)
		M.push_back(m.GetDiagonal(i));
            }
        }
      return *this;   
    }  
} 

FCmatrixBanded FCmatrixBanded :: operator+(const FCmatrix &m) const
{
  FCmatrixBanded m1 (m.Get_nRows());
  if(m.GetName()=="FCmatrixBanded")    
    if(check_comp (m,__PRETTY_FUNCTION__))
      for(int i = 0; i < 3; i++)
	m1[i] = GetDiagonal(i) + m.GetDiagonal(i);
  
  return m1;
}

FCmatrixBanded FCmatrixBanded :: operator-(const FCmatrix &m) const
{
  FCmatrixBanded m1 (m.Get_nRows());
  if(m.GetName()=="FCmatrixBanded")
    if(check_comp (m,__PRETTY_FUNCTION__))
      for(int i = 0; i < 3; i++)
	m1[i] = GetDiagonal(i) - m.GetDiagonal(i);
  
  return m1;  
}

FCmatrixFull FCmatrixBanded :: operator*(const FCmatrix &m) const
{
  int N = Get_nRows();
  FCmatrixFull res (N, N);
  if(m.GetName()=="FCmatrixBanded")
    if(check_comp (m,__PRETTY_FUNCTION__))
      for(int i = 0; i < N; i++)
	for (int j = 0; j < N; j++)
	  res[i][j] = (GetRow(i)).dot(m.GetCol(j));
  
  return res;
}

FCmatrixBanded FCmatrixBanded :: operator*(double lambda) const
{
  FCmatrixBanded m1 (Get_nRows());
  for(int i = 0; i < 3; i++)
    m1[i] = GetDiagonal(i) * lambda;
  
  return m1;  
}

Vec FCmatrixBanded :: operator*(const Vec &v) const
{
  int N = Get_nRows();
  Vec v1(N);
  
  for (int i = 0; i < N; i++)
    v1[i] = GetRow(i).dot (v);
    
  return v1;
}

Vec& FCmatrixBanded :: operator[](int i) 
{
  return M[i];
}

FCmatrixBanded FCmatrixBanded :: Trans()
{
  FCmatrixBanded m1(Get_nRows());
  for (int i = 0; i < 3; i++)
    m1[i] = GetDiagonal(2-i);

  return m1;
}


int FCmatrixBanded :: Get_nRows() const
{
  return M[1].GetSize();
}

int FCmatrixBanded :: Get_nCols() const
{
  return M[1].GetSize();
}


int FCmatrixBanded :: GetRowMax(int i) const
{
}

int FCmatrixBanded :: GetColMax(int i) const
{
}

Vec FCmatrixBanded :: GetRow(int i) const
{
  if (i < Get_nCols() && i >= 0)
    {
      int N = Get_nRows();
      Vec v(Get_nRows());
  
      for (int j = 0; j < N; j++)
	{
	  if (j == i)
	    v[j] = M[1][i];
	  else if (j == i-1)
	    v[j] = M[0][i-1];
	  else if (j == i+1)
	    v[j] = M[2][i];
	  else
	    v[j] = 0;
	}
      return v;
    }

  else
    return GetRow(0);
}

Vec FCmatrixBanded :: GetCol(int i) const
{
  if (i < Get_nCols() && i >= 0)
    {
      int N = Get_nCols();
      Vec v(Get_nCols());
  
      for (int j = 0; j < N; j++)
	{
	  if (j == i)
	    v[j] = M[1][i];
	  else if (j == i-1)
	    v[j] = M[2][i-1];
	  else if (j == i+1)
	    v[j] = M[0][i];
	  else
	    v[j] = 0;
	}

      return v;
    }
  else
    return GetCol(0);
}

Vec FCmatrixBanded::GetDiagonal (int i) const
{
  if (i< 3 && i >0)
    return M[i];
  else
    return M[1];
}

double FCmatrixBanded::Determinant() const
{
  double determinant = det (Get_nRows()-1);
  return determinant;
}

double FCmatrixBanded::det (int i) const
{
  if (i == 0)
    return M[1][0];
  else if (i == -1)
    return 1;
  else if (i == -2)
    return 0;
  else
    {
      double res = M[1][i]*det(i-1) - M[0][i-1] * M[2][i-1] * det(i-2);
      return res;
    }
}

void FCmatrixBanded :: Print() const
{
  int N = Get_nRows ();
  
  for (int i = 0; i < N; i++)
    {
      GetRow(i).Print();
      cout << endl;
    }
}

FCmatrixBanded operator*(double l, FCmatrixBanded &mtx)
{
  return mtx*l;
}
