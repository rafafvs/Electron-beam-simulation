#include "FCmatrix.h"

FCmatrix::FCmatrix (){}

FCmatrix::FCmatrix (double** fM, int fm, int fn){}

FCmatrix::FCmatrix (double* fM, int fm, int fn){}

FCmatrix::FCmatrix (int fm, int fn){}

FCmatrix::FCmatrix (vector<Vec> v1){}

FCmatrix::~FCmatrix (){}

void FCmatrix::Print() const {}

string FCmatrix::GetName() const
{
  return classname;
}
