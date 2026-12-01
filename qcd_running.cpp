#include <stdio.h>
#include <math.h>
#include "qcd_running.h"
#include "variables.h"

// ============================================================================================================
// 	All the calculations of Lambda
// ============================================================================================================

// Function xitla()
// ------------------------------------------------------------------------------------------------------------

//	On the running coupling constant in QCD
// M. Prosperi, M. Raciti and C. Simolo
// arXiv:hep-ph/0607209v2
// ------------------------------------------------------------------------------------------------------------

// nf : Number of active quarks, which changes by +/- 1 anytime \mu crosses a quark thresold mf   ... Page No. -4

#define b0(nf) (33.0 - 2.0 * nf)                                                                                                                                   // ... Eq(16)
#define b1(nf) (6.0 * (153.0 - 19.0 * nf) / pow(b0(nf), 2))                                                                                                        // ... Eq(16)
#define als2(nf, x, xlb) (12.0 * pi / (b0(nf) * log(pow(x, 2) / pow(xlb, 2))) * (1.0 - b1(nf) * log(log(pow(x, 2) / pow(xlb, 2))) / log(pow(x, 2) / pow(xlb, 2)))) // ... Eq(29)
#define aa(nf) (12.0 * pi / b0(nf))
#define bb(nf) (b1(nf) / aa(nf))
#define xit(a, b, x) (a / 2.0 * (1.0 + sqrt(1.0 - 4 * b * log(x)))) //... eq(29)  little modified

//	On the running coupling constant in QCD
// M. Prosperi, M. Raciti and C. Simolo
// arXiv:hep-ph/0607209v2
// ------------------------------------------------------------------------------------------------------------

double xitla(int no, double alp, double acc) // acc : is the tolerance value
{                                            // no : Number of loops.
                                             // Iteration function to determine improved lambda's
    // This function can determine 1-loop or 2-loop lambda's

    double q, xlb, xx, y1, y2, dy, x;
    double a, b;

    double nf = 5;
    q = mz;
    xlb = q * exp(-aa(nf) / alp / 2.0); // Scale parameter Lambda. Page 4, eq (4)
                                        // For one loop
    if (no == 1)
        return (xlb);

    do // For two loop. Page 13, eq(23), eq(25)
    {
        x = log(pow(q, 2) / pow(xlb, 2)); // We choose mu to be mz. Determine Lambda such that alpha remains constant.
        a = aa(nf) / alp;                 //
        b = bb(nf) * alp;
        xx = xit(a, b, x);
        xlb = q * exp(-xx / 2.0);
        y1 = alp;
        y2 = als2(nf, q, xlb);
        dy = fabs(y2 - y1) / y1;
    } while (dy >= acc);

    return (xlb);
}

//	Function : xiter()
// ------------------------------------------------------------------------------------------------------------

//	On the running coupling constant in QCD
// M. Prosperi, M. Raciti and C. Simolo
// arXiv:hep-ph/0607209v2
// ------------------------------------------------------------------------------------------------------------

double xiter(double q, double xlb1, int nf1, double xlb, int nf2, double acc)
{
    double y1, y2, dy, xlb2, xx, x, alp;
    double a, b;

    xlb2 = xlb;

    do
    {
        x = log(pow(q, 2) / pow(xlb2, 2));
        alp = als2(nf1, q, xlb1);
        a = aa(nf2) / alp;
        b = bb(nf2) * alp;
        xx = xit(a, b, x);
        xlb2 = q * exp(-xx / 2);
        y1 = als2(nf1, q, xlb1);
        y2 = als2(nf2, q, xlb2);
        dy = fabs(y2 - y1) / y1;
    } while (dy >= acc);

    return (xlb2);
}

#undef b0
#undef b1
#undef als2
#undef aa
#undef bb
#undef xit

//	Function : alsini()
// ------------------------------------------------------------------------------------------------------------

//	On the running coupling constant in QCD
// M. Prosperi, M. Raciti and C. Simolo
// arXiv:hep-ph/0607209v2
// ------------------------------------------------------------------------------------------------------------

void alsini(double acc)
{
    double xlb[7];
    double amc = mc0;
    double amb = mb0;
    double amt = mt0;

    xlb1[1] = 0.0;
    xlb1[2] = 0.0;
    xlb2[1] = 0.0;
    xlb2[2] = 0.0;

    // Equation (35), Page No. 17
    // For 1- loop calculations.

    if (n0 == 3)
    {
        xlb[3] = xlambda;
        xlb[4] = xlb[3] * pow((xlb[3] / amc), (2.0 / 25.0));
        xlb[5] = xlb[4] * pow((xlb[4] / amb), (2.0 / 23.0));
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0));
    }
    else if (n0 == 4)
    {
        xlb[4] = xlambda;
        xlb[5] = xlb[4] * pow((xlb[4] / amb), (2.0 / 23.0));
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0));
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0));
    }
    else if (n0 == 5)
    {
        xlb[5] = xlambda;
        xlb[4] = xlb[5] * pow((xlb[5] / amb), (-2.0 / 25.0));
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0));
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0));
    }
    else if (n0 == 6)
    {
        xlb[6] = xlambda;
        xlb[5] = xlb[6] * pow((xlb[6] / amt), (-2.0 / 23.0));
        xlb[4] = xlb[5] * pow((xlb[5] / amb), (-2.0 / 25.0));
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0));
    }

    for (int i = 1; i <= 6; i++)
        xlb1[i] = xlb[i];

    // Same thing as before for 2-loop calculations.
    // For Details go through Page 17

    if (n0 == 3)
    {
        xlb[3] = xlambda;
        xlb[4] = xlb[3] * pow((xlb[3] / amc), (2.0 / 25.0)) * pow((2.0 * log(amc / xlb[3])), (-107.0 / 1875.0));
        xlb[4] = xiter(amc, xlb[3], 3, xlb[4], 4, acc);
        xlb[5] = xlb[4] * pow((xlb[4] / amb), (2.0 / 23.0)) * pow((2.0 * log(amb / xlb[4])), (-963.0 / 13225.0));
        xlb[5] = xiter(amb, xlb[4], 4, xlb[5], 5, acc);
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0)) * pow((2.0 * log(amt / xlb[5])), (-321.0 / 3381.0));
        xlb[6] = xiter(amt, xlb[5], 5, xlb[6], 6, acc);
    }
    else if (n0 == 4)
    {
        xlb[4] = xlambda;
        xlb[5] = xlb[4] * pow((xlb[4] / amb), (2.0 / 23.0)) * pow((2.0 * log(amb / xlb[4])), (-963.0 / 13225.0));
        xlb[5] = xiter(amb, xlb[4], 4, xlb[5], 5, acc);
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0)) * pow((2.0 * log(amc / xlb[4])), (107.0 / 2025.0));
        xlb[3] = xiter(amc, xlb[4], 4, xlb[3], 3, acc);
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0)) * pow((2.0 * log(amt / xlb[5])), (-321.0 / 3381.0));
        xlb[6] = xiter(amt, xlb[5], 5, xlb[6], 6, acc);
    }
    else if (n0 == 5)
    {
        xlb[5] = xlambda;
        xlb[4] = xlb[5] * pow((xlb[5] / amb), (-2.0 / 25.0)) * pow((2.0 * log(amb / xlb[5])), (963.0 / 14375.0));
        xlb[4] = xiter(amb, xlb[5], 5, xlb[4], 4, acc);
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0)) * pow((2.0 * log(amc / xlb[4])), (107.0 / 2025.0));
        xlb[3] = xiter(amc, xlb[4], 4, xlb[3], 3, acc);
        xlb[6] = xlb[5] * pow((xlb[5] / amt), (2.0 / 21.0)) * pow((2.0 * log(amt / xlb[5])), (-321.0 / 3381.0));
        xlb[6] = xiter(amt, xlb[5], 5, xlb[6], 6, acc);
    }
    else if (n0 == 6)
    {
        xlb[6] = xlambda;
        xlb[5] = xlb[6] * pow((xlb[6] / amt), (-2.0 / 23.0)) * pow((2.0 * log(amt / xlb[6])), (321.0 / 3703.0));
        xlb[5] = xiter(amt, xlb[6], 6, xlb[5], 5, acc);
        xlb[4] = xlb[5] * pow((xlb[5] / amb), (-2.0 / 25.0)) * pow((2.0 * log(amb / xlb[5])), (963.0 / 14375.0));
        xlb[4] = xiter(amb, xlb[5], 5, xlb[4], 4, acc);
        xlb[3] = xlb[4] * pow((xlb[4] / amc), (-2.0 / 27.0)) * pow((2.0 * log(amc / xlb[4])), (107.0 / 2025.0));
        xlb[3] = xiter(amc, xlb[4], 4, xlb[3], 3, acc);
    }

    for (int i = 1; i <= 6; i++)
        xlb2[i] = xlb[i];
}

// ============================================================================================================
// -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . --
// ============================================================================================================

// ============================================================================================================
// 	All the calculations of Running QCD Coupling constants : alpha_s
// ============================================================================================================

//  Running of the QCD coupling at scale Q and perturbative order N:
//  alphas()

//	On the running coupling constant in QCD
// M. Prosperi, M. Raciti and C. Simolo
// arXiv:hep-ph/0607209v2
// ------------------------------------------------------------------------------------------------------------

// ------------------------------------------------------------------------------------------------------------

#define b0(nf) (33.0 - 2.0 * nf)
#define b1(nf) (6.0 * (153.0 - 19.0 * nf) / pow(b0(nf), 2))
#define als1(nf, x) (12.0 * pi / (b0(nf) * log(pow(x, 2) / pow(xlb[nf], 2))))
#define als2(nf, x) (12.0 * pi / (b0(nf) * log(pow(x, 2) / pow(xlb[nf], 2))) * (1.0 - b1(nf) * log(log(pow(x, 2) / pow(xlb[nf], 2))) / log(pow(x, 2) / pow(xlb[nf], 2))))

double falphas(double q, int n)
{
    double xlb[7];
    int nf;

    if (n == 1)
    {
        for (int i = 1; i <= 6; i++)
            xlb[i] = xlb1[i];
    }
    else
    {
        for (int i = 1; i <= 6; i++)
            xlb[i] = xlb2[i];
    }

    if (q < mc0)
        nf = 3;
    else if (q <= mb0)
        nf = 4;
    else if (q <= mt0)
        nf = 5;
    else
        nf = 6;

    if (n == 1)
        return (als1(nf, q)); // Page 4, eq(6)
    else
        return (als2(nf, q)); // page 14, eq(29)
}

#undef b0
#undef b1
#undef als1
#undef als2

// ============================================================================================================
// -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . --
// ============================================================================================================

// ============================================================================================================
// 	Calculating the pole mass of the quarks. Running masses of the quarks
// ============================================================================================================

// Function : runm()
// The running of the quark masses at scale Q and with NF quark flavors:
// ------------------------------------------------------------------------------------------------------------

// QCD Corrections to Hardonic Higgs Decays
// A. Djouadi, M. Spira, P.M.Zerwas
//
// Scheme dependence of the next-to-next-to-leading QCD corrections to Lambda_tot (H0 -> hardons) and the spurious QCD infrared fixed point
// S.G.Gorishny, A.L.Kataev and S.A.Larin
// Physical Review D, Vol 43, No 5

// A fresh look into the heavy quark-mass values
// S. Narison
// Physics LeRe~B 341 (1994) 73-83
// ------------------------------------------------------------------------------------------------------------

#define b0(nf) ((33.0 - 2.0 * nf) / 12.0)                                                                 // Ref 2.. Eq(2.7)
#define b1(nf) ((102.0 - 38.0 / 3.0 * nf) / 16.0)                                                         // Ref 2.. Eq(2.7)
#define b2(nf) ((2857.0 / 2.0 - 5033.0 / 18.0 * nf + 325.0 / 54.0 * pow(nf, 2)) / 64.0)                   // Ref 2.. Eq(2.7)
#define g0(nf) (1.0)                                                                                      // Ref 2.. Eq(2.8)
#define g1(nf) ((202.0 / 3.0 - 20.0 / 9.0 * nf) / 16.0)                                                   // Ref 2.. Eq(2.8)
#define g2(nf) ((1249.0 - (2216.0 / 27.0 + 160.0 / 3.0 * zeta3) * nf - 140.0 / 81.0 * pow(nf, 2)) / 64.0) // Ref 2.. Eq(2.8)
#define c1(nf) (g1(nf) / b0(nf) - b1(nf) * g0(nf) / pow(b0(nf), 2))                                       // Ref 2.. Eq(3.6)
#define c2(nf) ((pow((g1(nf) / b0(nf) - b1(nf) * g0(nf) / pow(b0(nf), 2)), 2) + g2(nf) / b0(nf) + pow(b1(nf), 2) * g0(nf) / pow(b0(nf), 3) - b1(nf) * g1(nf) / pow(b0(nf), 2) - b2(nf) * g0(nf) / pow(b0(nf), 2)) / 2.0)
#define tran(x, xk) (1.0 + coeff1 * falphas(x, 2) / pi + xk * pow((falphas(x, 2) / pi), 2) + coeff3 * pow((falphas(x, 2) / pi), 3))
#define cq(x, nf) (pow((2.0 * b0(nf) * x), (g0(nf) / b0(nf))) * (1.0 + c1(nf) * x + c2(nf) * pow(x, 2))) // Ref 2.. Eq(3.6)

double runm(double q, int nf)
{
    static int nn = 6;
    static double zeta3 = 1.202056903159594;
    int istrange = 0;

    // save istrange
    // 3-loop coeff3 in m_pole/m_running relation added 10/12/03

    double am[nn + 1], ymsb[nn + 1];
    double amt = mtpole;
    double coeff1, coeff3;

    double xmhat; // Check what this variable is doing here. I guess its not needed...
    double xmsb;
    double xkfac;
    double xk;
    double q0;

    nnlo = 1;
    // (always use nnlo now)
    // define the light quark masses
    double amc = 1.42;
    double amsb = 0.19;

    double ams = amsb;

    double acc = 1.0e-8; // Accuracy parameter

    if (idrflag != 1)
        coeff1 = 4.0 / 3.0;
    else
        coeff1 = 5.0 / 3.0;

    if (nnlo == 0)
        coeff3 = 0.0;
    else
        coeff3 = 101.45424;

    am[1] = 0.0;
    am[2] = 0.0;

    double amsd, amsu;
    double dd;

    int imsbar = 0; // Some mistake is there.. CHeck..

    if (imsbar == 1)
    {
        if (istrange == 0)
        {
            // --strange pole mass from msbar-mass at 1 GeV
            amsd = xlambda;
            amsu = 1.e8;
        L123:
            ams = (amsu + amsd) / 2;
            am[3] = ams;
            xmsb = ams / cq(falphas(ams, 2) / pi, 3) * cq(falphas(1.0, 2) / pi, 3) / tran(ams, 0.0);
            dd = (xmsb - amsb) / amsb;
            if (fabs(dd) >= acc)
            {
                if (dd <= 0.0)
                    amsd = am[3];
                else
                    amsu = am[3];
                goto L123;
            }
            istrange = 1;
        }
        am[3] = amsb;
    }
    else
    {
        ams = amsb;
        am[3] = ams;
    }

    //------------------------------------------------------------------------------------------------------------------------------------
    // Modifs jlk: to determine (perturbatively, at an order consistent with the pert level used in runm) mb(pole) from mb(mb)_msbar input:
    // mbmb= mb(mb)_msbar ; mbpole determined iteratively to acc. d-8
    //------------------------------------------------------------------------------------------------------------------------------------
    double xkb;
    double mbmbpole;
    double mbsave;
    if (imbmb == 0)
    {
        // imbmb is just a flag because this calculation is only needed once
        for (int i = 1; i <= 20; i++)
        {
            if (i == 1)
            {
                mbsave = 0.0;
                mbpole = mbmb;
            }
            if (nnlo == 0)
                xkb = 0.0;
            else
                xkb = 16.11 - 1.04 * (4.0 - (amsb + amc) / mbpole);

            if (i >= 3)
            {
                mb0 = mbpole; // amba=mbpole;
                alsini(1.e-8);
            }

            mbmbpole = mbmb * cq(falphas(mbpole, 2) / pi, 4) / cq(falphas(mbmb, 2) / pi, 4); // mbmbpole is mb(mbpole)
            mbpole = mbmbpole * tran(mbpole, xkb);                                           // tran(q,xk) is the usual pert.
                                                                                             // relation between mpole and mrun(mpole), see its def. above

            if (fabs(1.0 - mbsave / mbpole) < 1.e-8)
                break;
            mbsave = mbpole;
        }
        imbmb = 1;
    }

    // rest of calculation follows as before:
    //------------------------------------------------------------------------------------------------------

    am[3] = amsb;   // Strange quark mass
    am[4] = amc;    // Charm quark mass
    am[5] = mbpole; // amb									// Bottom quark mass
    am[6] = amt;    // Top quark mass
    xk = 16.110;

    for (int i = 1; i <= nf - 1; i++)
        xk = xk - 1.040 * (1.0 - am[i] / am[nf]);

    if (nf >= 4)
    {
        xmsb = am[nf] / tran(am[nf], 0.0);
        xmhat = xmsb / cq(falphas(am[nf], 2) / pi, nf);
    }
    else
    {
        xmsb = 0.0;
        xmhat = 0.0;
    }

    // Mass evolution of the quarks
    // Ref 1. Page - 3 Eq(4)
    // -------------------------------------------------------------------------------------------------------

    ymsb[3] = amsb;

    if (nf == 3)
    {
        ymsb[4] = ymsb[3] * cq(falphas(am[4], 2) / pi, 3) / cq(falphas(1.0, 2) / pi, 3);
        ymsb[5] = ymsb[4] * cq(falphas(am[5], 2) / pi, 4) / cq(falphas(am[4], 2) / pi, 4);
        ymsb[6] = ymsb[5] * cq(falphas(am[6], 2) / pi, 5) / cq(falphas(am[5], 2) / pi, 5);
    }
    else if (nf == 4)
    {
        ymsb[4] = xmsb;
        ymsb[5] = ymsb[4] * cq(falphas(am[5], 2) / pi, 4) / cq(falphas(am[4], 2) / pi, 4);
        ymsb[6] = ymsb[5] * cq(falphas(am[6], 2) / pi, 5) / cq(falphas(am[5], 2) / pi, 5);
    }
    else if (nf == 5)
    {
        ymsb[5] = xmsb;
        ymsb[4] = ymsb[5] * cq(falphas(am[4], 2) / pi, 4) / cq(falphas(am[5], 2) / pi, 4);
        ymsb[6] = ymsb[5] * cq(falphas(am[6], 2) / pi, 5) / cq(falphas(am[5], 2) / pi, 5);
    }
    else if (nf == 6)
    {
        ymsb[6] = xmsb;
        ymsb[5] = ymsb[6] * cq(falphas(am[5], 2) / pi, 5) / cq(falphas(am[6], 2) / pi, 5);
        ymsb[4] = ymsb[5] * cq(falphas(am[4], 2) / pi, 4) / cq(falphas(am[5], 2) / pi, 4);
    }

    // Number of quaeks which will contribute in the calculations : n0
    // The normalization scale : q0
    // -------------------------------------------------------------------------------------------------------

    if (q < amc)
    {
        n0 = 3;
        q0 = 1.0;
    }
    else if (q <= mbpole)
    {
        n0 = 4;
        q0 = amc;
    }
    else if (q <= amt)
    {
        n0 = 5;
        q0 = mbpole; // amb;
    }
    else
    {
        n0 = 6;
        q0 = amt;
    }

    if (nnlo == 1 && nf > 3)
        xkfac = tran(am[nf], 0.0) / tran(am[nf], xk);
    else
        xkfac = 1.0;

    return (ymsb[n0] * cq(falphas(q, 2) / pi, n0) / cq(falphas(q0, 2) / pi, n0) * xkfac);
}

#undef b0
#undef b1
#undef b2
#undef g0
#undef g1
#undef g2
#undef c1
#undef c2
#undef tran
#undef cq
