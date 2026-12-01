#ifndef _NUMERICX_H_
#define _NUMERICX_H_

#define max(x,y) (x>y)?x:y

double max1(double, double, double, double);
double min1(double, double, double, double);
int sgn(double);
double sign(double, double);

double gauss1(double (*f)(double), double a, double b, double eps);

#endif