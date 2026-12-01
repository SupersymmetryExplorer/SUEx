#ifndef TWOLOOPHIGGS_H
#define TWOLOOPHIGGS_H

#include <complex>

struct Derivatives
{
    double D1t;
    double DT1;
    double DT2;
    double Dc2t;
    double DT1T1;
    double DT2T2;
    double Dtt;
    double Dc2tc2t;
    double DT1t;
    double DT2t;
    double DT1T2;
    double Dtc2t;
    double DT1c2t;
    double DT2c2t;
    double Dtb;
    double DT1b;
    double DT2b;
    double DB1t;
    double DB2t;
    double DT1B1;
    double DT2B1;
    double DT1B2;
    double DT2B2;
    double Dbc2t;
    double DB1c2t;
    double DB2c2t;
    double DT1c2b;
    double DT2c2b;
    double Dc2tc2b;
    double Dcptpb;
    double Dcpttptb;
    double Dcpbptt;
    double Dcptptb;
    double Dcptmptt;
    double Dcpbmptb;
    double Dspbmptbspbptt;
    double Dsptmpttsptptb;
    double Dsptmpttspbmptb;
};

void su_DSZHiggs(double t,double mg,double T1,double T2,double st,double ct,double q,double mu,double tanb,double v2,double gs, int OS,double *S11,double *S22,double *S12);

void strfuncs(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double *F1, double *F2, double *F3);

double strF1ab(double t, double T1, double T2, double s2t, double c2t, double q);

double strF1c(double t, double mg, double T1, double s2t, double q);

double strF2ab(double T1, double T2, double s2t, double c2t, double q);

double strF2c(double t, double mg, double T1, double T2, double s2t, double q);

double strF3ab(double T1, double T2, double s2t, double c2t, double q);

double strF3c(double t, double mg, double T1, double T2, double s2t, double q);

void strsfuncs(double mg, double T1, double T2, double q, double A, double *sF2, double *sF3);

void strresfuncs(double t, double mg, double T1, double T2, double q, double *F2_s, double *sF2_A, double *sF3_A);

void strdfuncs(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double At, double X,
               double *DF1, double *DF2, double *DF3, double *DsF2, double *DsF3);

void su_DSZodd(double t, double mg, double T1, double T2, double st, double ct, double q, double mu, double tanb,
               double v2, double gs, double *DMA);

void strfuncsodd(double t, double mg, double T1, double T2, double s2t, double q, double A, double *FA, double *FA_A);

double strFAab(double T1, double T2, double s2t, double q);

double strFAc(double t, double mg, double T1, double T2, double s2t, double A, double q);

double strresFAc(double t, double mg, double T1, double q);

void su_ewsb2loop(double t, double mg, double T1, double T2, double st, double ct, double q, double mu, double tanb,
                  double vv, double gs, double *S1, double *S2);

void strfuncstad(double t, double mg, double T1, double T2, double s2t, double c2t, double q, double *F2l, double *G2l);

double strF2lc(double t, double mg, double T1, double T2, double s2t, double c2t, double q);

double strG2lc(double t, double mg, double T1, double T2, double s2t, double q);

void su_DDSHiggs(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
                 double sb, double cb, double q, double mu, double tanb, double vv, double *S11, double *S12, double *S22);

void su_DDSodd(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
               double sb, double cb, double q, double mu, double tanb, double vv, double *DMA);

void su_DDStad(double t, double b, double A0, double T1, double T2, double B1, double B2, double st, double ct,
               double sb, double cb, double q, double mu, double tanb, double vv, double *S1, double *S2);

void makefuncs(double t,double b,double A0,double T1,double T2,double B1,double B2,double s2t,double c2t,double s2b,double c2b,
          double q,double mu,double vv,double tanb,double *F1t,double *F2t,double *F3t,double *F4t,double *F1b,double *F2b,double *F3b,double *F4b,double *F5,double *F6,
          double *Ft,double *Fb,double *Gt,double *Gb,double *FAp);

void makederiv(double t,double b,double A0,double T1,double T2,double B1,double B2,double s2t,double c2t,double s2b,double c2b, double q,double mu,double vv,double tanb, struct Derivatives *deriv);

double myAA(double m, double q);

double myB0(double q, double m1, double m2, double mu2);

double Omega(double a, double b);

double myB1(double p, double m1, double m2, double q);

double myG(double p, double m1, double m2, double q);

double phi(double x, double y, double z);

double myphi(double x, double y, double z);

double delt(double x, double y, double z);

double Li2(double x);

std::complex<double> CLI2(std::complex<double> z);

std::complex<double> CSPEN(std::complex<double> zz);

void SU_taubot(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
              double sb, double cb, double q, double mu, double tanb, double vv,
              double *S11, double *S12, double *S22);

void SU_taubotodd(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
                  double sb, double cb, double q, double mu, double tanb, double vv, double *DMA);

void SU_taubottad(double t, double b, double T1, double T2, double B1, double B2, double st, double ct,
                  double sb, double cb, double q, double mu, double tanb, double vv, double *S1, double *S2);

void makefuncstau(double t, double b, double T1, double T2, double B1, double B2,
                  double s2t, double c2t, double s2b, double c2b, double q, double mu, double vv, double tanb,
                  double *F1t, double *F2t, double *F3t, double *F4t, double *F1b, double *F2b,
                  double *F3b, double *F4b, double *F5, double *F6, double *Ft, double *Fb,
                  double *Gt, double *Gb, double *FAp);

double tauF1q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauF2q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauF3q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauF4q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauF5q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauF6q(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauFq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
             double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauGq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
             double s2b, double c2b, double q, double mu, double vv, double tanb);

double tauFAq(double t, double b, double T1, double T2, double B1, double B2, double s2t, double c2t,
              double s2b, double c2b, double q, double mu, double vv, double tanb);

void SU_tausqHiggs(double t, double A0, double BL, double T1, double T2, double st, double ct,
                   double q, double mu, double tb, double v2, int OS,
                   double *S11, double *S22, double *S12);

void taufuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu, double *F1, double *F2, double *F3);

double tauF1ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu);

double tauF1c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu);

double tauF2ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu);

double tauF2c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu);

double tauF3ab(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu);

double tauF3c(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu);

void tauresfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double cb, double sb, double q, double mu, double *F2_s);

void tausfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu, double At, double ht, double *dmuF2,
               double *dmuF3, double *dAtF2, double *dAtF3, double *DM12, double *DM22);

void taudfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
               double cb, double sb, double q, double mu, double A, double v2, double *DF1,
               double *DF2, double *DF3, double *DdmuF2, double *DdmuF3, double *DdAtF2, double *DdAtF3);

void SU_tausqodd(double t, double A0, double BL, double T1, double T2, double st, double ct,
                 double q, double mu, double tb, double v2, double *DMA);

void taufuncsodd(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double cb, double sb, double q, double mu, double *FA, double *FA_A);

double tauFAab(double t,double A0,double BL,double T1,double T2,double s2t,double c2t,double cb,double sb,double q,double mu);

double tauFAc(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
              double cb, double sb, double q, double mu);

double tauresFAc(double t,double A0,double BL,double T1,double T2,double s2t,double c2t,double cb,double sb,double q,double mu);

void SU_tausqtad(double t, double A0, double BL, double T1, double T2, double st, double ct,
                 double q, double mu, double tb, double vv, double *S1, double *S2);

void tautadfuncs(double t, double A0, double BL, double T1, double T2, double s2t, double c2t,
                 double q, double mu, double sb, double cb, double *F2l, double *G2l);

void subh_hdec(double ma, double tanb, double mq, double mur, double md, double mtop,
               double au, double ad, double *mu, double mchi0, double *mhp, double *hmp,
               double *mch, double *sa, double *ca, double *tanba, double mglu);

void gfun_hdec(double ma, double tanb, double mq, double mur, double md, double mtop,
               double at, double ab, double *mu, double mglu, double *dlam1, double *dlam2,
               double *dlam3, double *dlam4, double *dlam5, double *dlam6, double *dlam7);

double t_hdec(double *X, double *Y, double *Z);

void delmb_hdec(double ma, double tanb, double mq, double mur, double md, double at,
                double ab, double *mu, double mglu, double mtop, double *deltamt,
                double *deltamb, double *stop12, double *stop22, double *sbot12, double *sbot22);

std::complex<double> f0_hdec(double m1, double m2, double qsq);

#endif
