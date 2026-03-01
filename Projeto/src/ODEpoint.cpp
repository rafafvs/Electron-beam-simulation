#include "ODEpoint.h"
#include <iostream>

using namespace std;

ODEpoint::ODEpoint()
{
  Ndim = 0;
}

ODEpoint::ODEpoint(double time, vector<double> xn)
{
  Ndim = xn.size();
  var = xn;
  t = time;
}

ODEpoint::ODEpoint(double time, double* xn, int N)
{
  Ndim = N;
  for (int i = 0; i < N; i++)
    var.push_back(xn[i]);
  t = time;
}

ODEpoint::ODEpoint(const ODEpoint &p)
{
  t = p.Get_Time();
  var = p.Get_Var_vec();
  Ndim = p.GetNdim();
}

ODEpoint::~ODEpoint()
{}

double ODEpoint::Get_Time () const
{
  return t;
}

vector<double> ODEpoint::Get_Var_vec() const
{
  return var;
}

double* ODEpoint::Get_Var_ptr() const
{
  double *v = new double[Ndim];
  for (int i = 0; i < Ndim; i++)
    v[i] = var[i];

  return v;
}

double* ODEpoint::Get_VarTime() const
{
  double *v = new double[Ndim+1];
  v[0] = t;
  for (int i = 0; i < Ndim; i++)
    v[i+1] = var[i];

  return v;
}

int ODEpoint::GetNdim () const 
{
  return Ndim;
}
 
void ODEpoint::Set_Time (double time)
{
  t = time;
}
void ODEpoint::Set_Var(vector<double> xn)
{
  var.clear();
  var = xn;
  Ndim = xn.size();
}

void ODEpoint::Set_Var(double *xn, int dim)
{
  var.clear();
  for (int i = 0; i < dim; i++)
    var.push_back (xn[i]);
  Ndim = dim;
}

ODEpoint& ODEpoint::operator=(const ODEpoint& p)
{
  if (this != &p)
    {
      t = p.Get_Time();
      var.clear();
      var = p.Get_Var_vec();
      Ndim =p.GetNdim();
    }

  return *this;
}

ODEpoint ODEpoint::operator+(const ODEpoint& p) const
{
  if (Ndim != p.GetNdim())
    {
      cout << "Invalid dimensions on calling " << __PRETTY_FUNCTION__ << endl;
      cout << "Empty ODEpoint returned" << endl;
      ODEpoint res;
      return res;
    }
  else
    {
      vector<double> sum;
      for (int i = 0; i < Ndim; i++)
	{
	  sum.push_back(var[i] + p[i]);
	}
      
      ODEpoint res (t, sum);
      return res;
    } 
}
ODEpoint ODEpoint::operator-(const ODEpoint& p) const
{
  if (Ndim != p.GetNdim())
    {
      cout << "Invalid dimensions on calling " << __PRETTY_FUNCTION__ << endl;
      cout << "Empty ODEpoint returned" << endl;
      ODEpoint res;
      return res;
    }
  else
    {
      vector<double> dif;
      for (int i = 0; i < Ndim; i++)
	{
	  dif.push_back(var[i] - p[i]);
	}
      
      ODEpoint res (t, dif);
      return res;
    }
}

ODEpoint ODEpoint::operator*(const double l) const
{
  vector<double> prod;
  for (int i = 0; i < Ndim; i++)
    {
      prod.push_back(var[i] * l);
    }
      
  ODEpoint res (t, prod);
  return res; 
}

double& ODEpoint::operator[](int i)
{
  if (i < 0 && i >= Ndim)
    {
      return var[0];
    }

  else
    {
      return var[i];
    }
}

const double& ODEpoint::operator[](int i) const
{
  if (i < 0 && i >= Ndim)
    {
      return var[0];
    }

  else
    {
      return var[i];
    }
}

void ODEpoint::Print() const
{
  cout << "[" << t << ", (";
  for (int i = 0; i < Ndim; i++)
    {
      cout << var[i];
      if (i != Ndim-1)
	cout << ", ";
    }
  cout << ")]"; 
}
