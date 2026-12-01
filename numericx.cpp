#include <stdio.h>
#include <math.h>
#include "numericx.h"

double max1(double a1,double a2,double a3,double a4)
{
	double a5,a6;
	a5 = (a1>a2)?a1:a2;
	a6 = (a3>a4)?a3:a4;
	a1 = (a5>a6)?a5:a6;
	return(a1);
	}

double min1(double a1,double a2,double a3,double a4)
{
	double a5,a6;
	a5 = (a1<a2)?a1:a2;
	a6 = (a3<a4)?a3:a4;
	a1 = (a5<a6)?a5:a6;
	return(a1);
	}
		
int sgn(double x)
{
	if(x>=0) return 1;
	return -1;
	}	

double sign(double x,double y)
{
	if(y>=0) return fabs(x);
	return -fabs(x);
	}			

/*    
int isnan(double x)
{
	return (x!=x);
	}
	
int isinf(double x) 
{ 
	return (!isnan(x) && isnan(x - x)); 
	}
*/



//
//
// -------------------------------------------------------------------------------

double gauss1(double (*f)(double), double a, double b, double eps)
{
    double cons = 1.0e-25;

    double w[] = {
        0.0000000000000000000000000000,
        0.1012285362903762591525313543,
        0.2223810344533744705443559944,
        0.3137066458778872873379622020,
        0.3626837833783619829651504493,
        0.0271524594117540948517805725,
        0.0622535239386478928628438370,
        0.0951585116824927848099251076,
        0.1246289712555338720524762822,
        0.1495959888165767320815017305,
        0.1691565193950025381893120790,
        0.1826034150449235888667636680,
        0.1894506104550684962853967232};

    double x[] = {
        0.0000000000000000000000000000,
        0.9602898564975362316835608686,
        0.7966664774136267395915539365,
        0.5255324099163289858177390492,
        0.1834346424956498049394761424,
        0.9894009349916499325961541735,
        0.9445750230732325760779884155,
        0.8656312023878317438804678977,
        0.7554044083550030338951011948,
        0.6178762444026437484466717640,
        0.4580167776572273863424194430,
        0.2816035507792589132304605015,
        0.0950125098376374401853193354};

    double delta = cons * fabs(a - b);
    double gauss11 = 0;
    double aa = a;
    double y, bb, c1, c2, s8, s16, u;

    for (;;)
    {
        y = b - aa;
        if (fabs(y) <= delta)
            return gauss11;
    l2:
        bb = aa + y;
        c1 = 0.5 * (aa + bb);
        c2 = c1 - aa;
        s8 = 0.0;
        s16 = 0.0;
        for (int i = 1; i <= 4; i++)
        {
            u = x[i] * c2;
            s8 = s8 + w[i] * (f(c1 + u) + f(c1 - u));
        }

        for (int i = 5; i <= 12; i++)
        {
            u = x[i] * c2;
            s16 = s16 + w[i] * (f(c1 + u) + f(c1 - u));
        }
        s8 = s8 * c2;
        s16 = s16 * c2;
        if (fabs(s16 - s8) > eps * (1.0 + fabs(s16)))
            break;

        gauss11 += s16;
        aa = bb;
    }

    y = 0.5 * y;
    if (fabs(y) > delta)
        goto l2;

    printf("\nTOO HIGH ACCURACY REQUIRED");
    gauss11 = 0.0;
    return gauss11;
}
