#include "vec.h"
#include <iostream>

using namespace std;

// Função de verificação a da compatibilidade de dimensão de dois objetos
bool Vec::check_comp (int N1, int N2, const char* function)
{
  if (N1 == N2)
    return true;
  
  else
    {
      cout << "ERROR: Operating on vectors of different dimensions on calling " << function << ". Result may be corrupted." << endl;
      return false;
    }
}

/* Default Constructor
 * Input: -
 * Output: novo objeto da classe Vec com 1 entrada a 0
 */
Vec::Vec ()
{
  N = 1;
  entries = new double[1];
  entries[0] = 0;
}

/* Construtor a partir do número de entradas
 * Input: número de entradas N
 * Output: novo objeto da classe Vec com N entradas
 */

Vec::Vec (int n)
{
  N = n;
  
  entries = new double[n];

  for (int i = 0; i < n; i++)
    entries[i] = 0;
}

/* Construtor a partir do número de entradas e do valor a inicializar
 * Input: número de entradas N e o valor val a inicializar as entradas
 * Output: novo objeto da classe Vec com N entradas
 */

Vec::Vec (int n, double val)
{
  entries = new double[n];
  N = n;

  for (int i = 0; i < n; i++)
    entries[i] = val;
}

/* Construtor a partir do número de entradas e de um ponteiro de doubles
 * Input: número de entradas N e ponteiro de doubles com o array de valores a
 * a inicializar o vetor
 * Output: novo objeto da classe Vec com N entradas e os valores do array
 */

Vec::Vec (int n, double *db)
{
  entries = new double[n];
  N = n;

  for (int i = 0; i < n; i++)
    entries[i] = db[i];
}

/* Copy constructor
 * Input: objeto da classe Vec
 * Output: novo objeto da classe Vec com os mesmos valores do objeto fornecido
 */

Vec::Vec (const Vec &v1)
{

  entries = new double[v1.N];
  
  N = v1.N;
  
  for(int i = 0; i<N; i++)
    entries[i] = v1.entries[i];
}

/* Destructor da classe Vec
 */

Vec::~Vec ()
{
  delete[] entries;
}

/* Função: Vec::SetEntries
 * Input: dimensão do novo array, array de doubles
 * Output: altera de raiz as entradas do objeto, a partir de um array de doubles
 */

void Vec::SetEntries (int n, double *db)
{
  if (N != n)
    {
      delete[] entries;
      entries = new double[n];
      N = n;
    }

  for (int i = 0; i < n; i++)
    entries[i] = db[i];
}

/* Operador = (Copy assignment)
 */

Vec & Vec::operator= (const Vec &v)
{
  if (this != &v)
    {
      if (N==v.N)
	for (int i = 0; i < N; i++)
	  entries[i] = v.entries[i];

      else
	{
	  N=v.N;
	  delete[] entries;
	  entries = new double[N];
	  for(int i = 0; i<N ; i++)
	    entries[i] = v.entries[i];
	}
    }

  return *this;
}

/* Operador +
 */

Vec Vec::operator+ (const Vec &v)
{
  double v1[N];
  if (check_comp (N, v.N, __PRETTY_FUNCTION__))
    {
      for(int i = 0 ; i < N ; i++)
	      v1[i] = entries[i]+v.entries[i]; 
    }
        
  Vec vecresult(N,v1);

  return vecresult;
}

/* Operador +=
 */

Vec & Vec::operator+= (const Vec &v)
{
  if (check_comp (N, v.N, __PRETTY_FUNCTION__))
    for(int i = 0 ; i < v.N ; i++)
      {
	entries[i] += v.entries[i];
      }
  return *this;
}

/* Operador -
 */

Vec Vec::operator- (const Vec &v)
{
  double v1[N];
  
  if (check_comp (N, v.N, __PRETTY_FUNCTION__))
    for(int i = 0 ; i < N ; i++)
      v1[i] = entries[i] - v.entries[i]; 
        
  Vec vecresult(N,v1);

  return vecresult;
}

/* Operador -=
 */

Vec & Vec::operator-= (const Vec &v)
{
  if (check_comp (N, v.N, __PRETTY_FUNCTION__))
    {
      for(int i=0;i<N; i++)
      	entries[i] -= v.entries[i];
    }
  return *this;
}

/* Operador - unário
 */

Vec Vec::operator- ()
{
  double res[N];
  for(int i=0;i<N;i++)
    res[i]= -entries[i];

  Vec vecresult(N, res);
  return vecresult;
}

/* Operador * vetorial
 */

Vec Vec::operator* (const Vec &v)
{
  double v1[N];
  
  if (check_comp (N, v.N, __PRETTY_FUNCTION__))
    for(int i = 0 ; i < N ; i++)
      v1[i] = entries[i] * v.entries[i]; 
        
  Vec vecresult(N,v1);

  return vecresult;
}

/* Operador * escalar
 */

Vec Vec::operator* (double c)
{
  double v1[N];

  for(int i = 0 ; i < N ; i++)
    v1[i] = entries[i] * c; 
        
  Vec vecresult(N,v1);

  return vecresult;
}

/* Operador []
 */

double& Vec::operator[] (int n)
{
  return entries[n];
}

/* Operador [] para Vec constantes
 */

double& Vec::operator[] (int n) const
{
  return entries[n];
}

/* Função produto interno
 */

double Vec::dot (const Vec & v2)
{
  double res = 0;
  if (check_comp (N, v2.N, __PRETTY_FUNCTION__))
    for (int i = 0; i < N; i++)
      res += entries[i] * v2.entries[i];

  return res;
}

double Vec::GetEntry (int n)
{
  return entries[n];
}

double Vec::GetEntry (int n) const
{
  return entries[n];
}

int Vec::GetSize ()
{
  return N;
}

int Vec::GetSize () const
{
  return N;
}

void Vec::Print ()
{
  cout << "[ ";
  
  for (int i = 0; i < N; i++)
    cout << entries[i] << " ";

  cout << "]";
}

void Vec::swap (int p1, int p2)
{
  if (p1 < N && p2 < N)
    {
      double i = entries[p1];
      entries[p1] = entries[p2];
      entries[p2] = i;
    }
}
