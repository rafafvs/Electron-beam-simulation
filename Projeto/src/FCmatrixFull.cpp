#include "FCmatrixFull.h"
#include <iostream>
#include <cstring>
#include <cmath> 

bool FCmatrixFull::check_comp (const FCmatrix &m2, const char* function) const
{
  if (strcmp (function, "FCmatrixFull FCmatrixFull::operator*(const FCmatrix&) const") == 0)
    {
      if (Get_nCols() == m2.Get_nRows())
	return true;
  
      else
	{
	  cout << "ERROR: Operating on matrices of different dimensions on calling " << function << ". Result may be corrupted." << endl;
	  return false;
	}
    }

  else
    {
      if (Get_nRows() == m2.Get_nRows() && Get_nCols() == m2.Get_nCols())
	return true;
  
      else
	{
	  if (strcmp (function, "FCmatrixFull FCmatrixFull::operator=(const FCmatrix&)") != 0)
	    cout << "ERROR: Operating on matrices of different dimensions on calling " << function << ". Result may be corrupted." << endl;
	  return false;
	}
    }
    
}

FCmatrixFull::FCmatrixFull ():FCmatrix()
{
  classname = "FCmatrixFull";
}

FCmatrixFull::FCmatrixFull (double** fM, int fn, int fm):FCmatrix(fM, fn, fm)
{
  
  for (int i = 0; i < fn; i++)
    {
      Vec v (fm, fM[i]);
      M.push_back (v);
    }
  classname = "FCmatrixFull";
  
}

FCmatrixFull::FCmatrixFull (double* fM, int fn, int fm):FCmatrix(fM, fn, fm)
{
  for (int i = 0; i < fn; i++)
    {
      Vec v (fm, (fM + i*fm));
      M.push_back (v);
    }
  classname = "FCmatrixFull";
}

FCmatrixFull::FCmatrixFull (int fn, int fm):FCmatrix(fn, fm)
{
  for (int i = 0; i < fn; i++)
    {
      Vec v (fm);
      M.push_back (v);
    }
  classname = "FCmatrixFull";
}

FCmatrixFull::FCmatrixFull (vector<Vec> v1):FCmatrix(v1)
{
  for (vector<Vec>::iterator iter = v1.begin(); iter != v1.end(); iter++)
    {
      Vec v1 = *iter;
      M.push_back (v1);
    }
  classname = "FCmatrixFull";
}

FCmatrixFull::FCmatrixFull (const FCmatrixFull& Mtx):FCmatrix()
{
  for (int i = 0; i < Mtx.Get_nRows(); i++)
    {
      Vec v (Mtx.GetRow(i));
      M.push_back (v);
    }
  classname = "FCmatrixFull";
}

FCmatrixFull::~FCmatrixFull ()
{}

FCmatrixFull FCmatrixFull :: operator=(const FCmatrix &m)
{
  if (this != &m)
    {
      if (check_comp (m, __PRETTY_FUNCTION__))
	for(int i=0; i<m.Get_nRows(); i++)
	  M[i] = m.GetRow(i);
      
      else
	{
	  M.clear();
	  for (int i =0; i<m.Get_nRows (); i++)
	    M.push_back (m.GetRow(i));
	}
    }
  return *this;
}

FCmatrixFull FCmatrixFull :: operator+(const FCmatrix &m) const //CORRECT
{
  FCmatrixFull m1 (Get_nRows(), Get_nCols());
  if (check_comp (m, __PRETTY_FUNCTION__))
    for(int i = 0 ; i<m.Get_nRows() ; i++)
      m1[i] = GetRow(i) + m.GetRow(i);
    
  return m1;
}

FCmatrixFull FCmatrixFull :: operator-(const FCmatrix &m) const //CORRECT
{
  FCmatrixFull m1 (Get_nRows(), Get_nCols());
  if (check_comp (m, __PRETTY_FUNCTION__))
    for(int i = 0 ; i<m.Get_nRows() ; i++)
      m1[i] = GetRow(i) - m.GetRow(i);
    
  return m1;
}

FCmatrixFull FCmatrixFull :: operator*(const FCmatrix &m) const //CORRECT
{
  FCmatrixFull m1 (Get_nRows(), m.Get_nCols());
  if (check_comp (m, __PRETTY_FUNCTION__))
    for(int i = 0 ; i<Get_nRows() ; i++) 
      for(int j = 0 ; j<m.Get_nCols() ; j++)
	m1[i][j] = (GetRow(i)).dot (m.GetCol(j));

  return m1;
}

FCmatrixFull FCmatrixFull::operator*(double lambda) const //CORRECT
{
  FCmatrixFull m1 (Get_nRows(), Get_nCols());
  for(int i = 0 ; i<Get_nRows() ; i++)
    {
      m1[i] = GetRow(i) *lambda;
    }
  return m1;
}

Vec FCmatrixFull :: operator*(const Vec &v) const //CORRECT
{
  Vec vecres (Get_nRows ());
  for(int i = 0 ; i < Get_nRows() ; i++) 
    vecres[i] = GetRow(i).dot (v);
    
  return vecres;
}

Vec& FCmatrixFull::operator[] (int i) //CORRECT
{
  return M[i];
}

FCmatrixFull FCmatrixFull::Trans() //CORRECT
{
  FCmatrixFull m1(Get_nCols(), Get_nRows());
  for (int i = 0; i < Get_nCols (); i++)
    m1[i] = GetCol(i);

  return m1;
}

int FCmatrixFull::Get_nRows () const //CORRECT
{
  return M.size();
}

int FCmatrixFull::Get_nCols () const //CORRECT
{
  return M[0].GetSize();
}

double FCmatrixFull::Determinant () const
{
  static bool no_zeros = false;
  int n = Get_nRows ();

  if (n == 1)
    return M[0][0];

  if (n == 2)
    return (M[0][0]*M[1][1] - M[0][1]*M[1][0]);

  int max_0ind = 0;
  int n_0row = 0;
  int n_0max = 0;
  int n_0col = 0;
  bool is_row = true;
  double det = 0;
  FCmatrixFull A(n-1, n-1);

  if (no_zeros == false)
    {
      for (int i = 0; i < n; i++)
	{
	  for (int j = 0; j<n ;j++)
	    {
	      if (M[i][j] == 0)
		n_0row++;
	      if (M[j][i] == 0)
		n_0col++;
	    }
      
	  if (n_0max < n_0row)
	    {
	      n_0max = n_0row;
	      max_0ind = i;
	      is_row = true;
	    }
      
	  if (n_0max < n_0col)
	    {
	      n_0max = n_0col;
	      max_0ind = i;
	      is_row = false;
	    }
	  n_0row = 0;
	  n_0col = 0;
	}
    }

  if (n_0max == 0)
    no_zeros = true;

  int a = 0;
  int b = 0;
  
  if (is_row == true)
    for (int i = 0; i < n; i++)
      {
	if (M[max_0ind][i] == 0)
	  continue;
	
	for (int i1 = 0; i1 < n; i1++)
	  {
	    if (i1 == max_0ind)
	      {
		a = -1;
		continue;
	      }
	    
	    for (int i2 = 0; i2 < n; i2++)
	      {
		if (i2 == i)
		  {
		    b = -1;
		    continue;
		  }
		A[i1+a][i2+b] = M[i1][i2];
	      }
	    b = 0;
	  }
	det += A.Determinant()*pow(-1, i)*M[max_0ind][i];
      }

  else
    for (int i = 0; i < n; i++)
      {
	if (M[i][max_0ind] == 0)
	  continue;

        for (int i1 = 0; i1 < n; i1++)
	  {
	    if (i1 == max_0ind)
	      {
		a = -1;
		continue;
	      }
	    
	    for (int i2 = 0; i2 < n; i2++)
	      {
		if (i2 == i)
		  {
		    b = -1;
		    continue;
		  }
		A[i2+b][i1+a] = M[i2][i1];
	      }
	    b = 0;
	  }
	det += A.Determinant()*pow(-1, i)*M[i][max_0ind];
      }
  return det;
}

int FCmatrixFull::GetRowMax(int i) const
{
  double max = 0;
  int max_index = 0;
  double val;
  for (int i1 = 0; i1 < Get_nCols (); i1++)
    {
      val = M[i][i1];
      if (abs(val) > max)
	{
	  max = abs(val);
	  max_index = i1;
	}
    }
  
  return max_index;
}

int FCmatrixFull::GetColMax(int j) const
{
  //VER MAIS TARDE
  double val;
  double sum = 0;
  double rat;
  double rat_max = 0;
  double ind_max = j;
  
  for (int i1 = j; i1 < Get_nRows (); i1++)
    {
      for (int i2 = 0; i2< Get_nCols(); i2++)
	if (i2 != j)
	  sum += abs(M[i1][i2]);

      rat = abs(M[i1][j]) / sum;

      if (rat_max < rat)
	{
	  rat_max = rat;
	  ind_max = i1;
	}
      
      sum = 0;
    }
  
  return ind_max;
}

Vec FCmatrixFull::GetRow (int i) const //CORRECT
{
  if (i < Get_nRows() && i >= 0)
    return M[i];
  else
    return M[0];
}

Vec FCmatrixFull::GetCol (int i) const //CORRECT
{
  if (i < Get_nCols() && i >= 0)
    {
      double d[Get_nRows()];
      for (int i1 = 0; i1 < Get_nRows(); i1++)
	{
	  d[i1] = M[i1][i];
	}
  
      Vec v(Get_nRows(), d);
      return v;
    }
  else
    return GetCol(0);
}

Vec FCmatrixFull::GetDiagonal (int i) const //CORRECT
{
}

void FCmatrixFull::swapRows(int i1, int i2) //CORRECT
{
  if (i1 < Get_nRows() && i1 > 0 && i2 < Get_nRows() && i2 > 0)
    {
      Vec l1 = M[i1];
      M[i1] = M[i2];
      M[i2] = l1;
    }
}

void FCmatrixFull::Print () const //CORRECT
{
  for (int i = 0; i < Get_nRows (); i++)
    {
      GetRow(i).Print();
      cout << endl;
    }
  cout << endl;
}

FCmatrixFull operator*(double l, FCmatrixFull &mtx)
{
  return mtx*l;
}
