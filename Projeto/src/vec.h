#ifndef H_VEC_H
#define H_VEC_H

class Vec
{
  int N;
  double *entries;
  bool check_comp (int, int, const char*);

 public:
  //Constructors
  Vec ();
  Vec (int);
  Vec (int, double);
  Vec (int, double*);
  Vec (const Vec &);

  //Destructor
  ~Vec ();

  void SetEntries (int, double*);

  //Operadores
  Vec & operator= (const Vec &);
  Vec operator+ (const Vec &);
  Vec & operator+= (const Vec &);
  Vec operator- (const Vec &);
  Vec & operator-= (const Vec &);
  Vec operator- ();
  Vec operator* (const Vec &);
  Vec operator* (double);
  double& operator[] (int);
  double& operator[] (int) const;
  double dot (const Vec &);

  double GetEntry (int);
  double GetEntry (int) const;
  int GetSize ();
  int GetSize () const;

  void Print();
  void swap (int, int);
};
#endif
