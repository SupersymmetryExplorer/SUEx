#include <stdio.h>
#include <math.h>
#include "sfermion.h"
#include "variables.h"
#include "loop_integrals.h"
#include "numericx.h"



//
// Calculates the sfermion masses including corrections, and the mixing angles for the 3d generation sfermions.
//
// The input parameters at EWSB scale are:
// 	mql,mur,mdr,mel,mer,mql1,mur1,mdr1,mel1,mer1: sfermion mass terms,
// 	al,at,ab,mu: 3d generation trilinear couplings and the parameter mu
//
// The outputs are the sfermions masses: mst,msb,msl,msu,msd,mse,msn.
//
//	The masses are ordered such that the lightest is 1 and the heaviest is 2. The mixing angles of 3 generation sfermion are in the common block
// common/su_outmix/thet,theb,thel (to be treated with care because of the ordering of the sfermion masses, when compared to other calculations).
// nb this routine also calculates sfermion masses and mixing in a different (bpmz) convention used in several other subroutines
// (the latter are passed via common/su_bpew/..)
// ----------------------------------------------------------------------------------------------------------------------------------------------------

int su_sfermion(double mql, double murpass, double mdrpass, double melpass, double merpass, double al, double at, double ab, double mu, double mst[], double msb[], double msl[], double msu[], double msd[], double mse[], double msn[])
{
    double mst1, mst2;
    mst1 = msttr1;
    mst2 = msttr2;

    double ct, st, mst1true, mst2true, mst22, mst12, mlrt, delt;
    double crll, crrr, crlr, rmb, rmt;
    double thettree, pscale;
    double b = beta;

    double mql1 = muq;
    double mur1 = mur;
    double mdr1 = mdr;
    double mel1 = mel;
    double mer1 = mer;

    double mur = murpass;
    double mdr = mdrpass;
    double mel = melpass;
    double mer = merpass;

    double tb = tan(b);

    // redefining s^2_w at EWSB scale:
    double cw = 1.0 / sqrt(1.0 + pow((g1ewsb / g2ewsb), 2));
    double sw = g1ewsb / g2ewsb * cw;
    double sw2ew = pow(sw, 2);
    const double sw2 = sw2ew;

    double pizz = 0.0;

    if (isnan(pizz) || pow(mz, 2) + pizz <= 0.0)
    {
        // Protections added non-pert or nan pb, uses tree-level values temporarily:
        pizz = 0.0;
        if (irge == irgmax)
            inonpert = -1;
    }

    double rmz = sqrt(pow(mz, 2) + pizz);
    double rmw = cw * rmz;
    double mzsave = mz;
    double mwsave = mw;
    mz = rmz;
    mw = rmw;

    // First two generations:  no mixing included

    // Up squarks:

    double mstl2 = pow(mql1, 2) + (0.50 - 2.0 / 3.0 * sw2) * pow(mz, 2) * cos(2.0 * b);
    double mstr2 = pow(mur1, 2) + 2.0 / 3.0 * sw2 * pow(mz, 2) * cos(2.0 * b);
    msu[1] = sqrt(mstl2);
    msu[2] = sqrt(mstr2);
    msu1 = msu[1]; // This variable is passing some value to oher functions
    msu1bp = msu[1];
    msu2 = msu[2];
    msu2bp = msu[2];

    //
    // Down squarks:

    double msbl2 = pow(mql1, 2) + (-0.50 + 1.0 / 3.0 * sw2) * pow(mz, 2) * cos(2.0 * b);
    double msbr2 = pow(mdr1, 2) - 1.0 / 3.0 * sw2 * pow(mz, 2) * cos(2.0 * b);
    msd[1] = sqrt(msbl2);
    msd[2] = sqrt(msbr2);
    msd1 = msd[1]; // This variable is passing some value to oher functions
    msd1bp = msd[1];
    msd2 = msd[2];
    msd2bp = msd[2];

    // Sleptons:

    double msel2 = pow(mel1, 2) + (-0.50 + sw2) * pow(mz, 2) * cos(2.0 * b);
    double mser2 = pow(mer1, 2) - sw2 * pow(mz, 2) * cos(2.0 * b);
    double msnl2 = pow(mel1, 2) + 0.50 * pow(mz, 2) * cos(2.0 * b);
    mse[1] = sqrt(msel2);
    mse[2] = sqrt(mser2);
    mse1 = mse[1]; // This variable is passing some value to oher functions
    mse1bp = mse[1];
    mse2 = mse[2];
    mse2bp = mse[2];

    if (msnl2 < 0.0)
    {
        msn[1] = 1.0;
        if (irge == irgmax)
            stnuerr = -1.0;
    }
    else
        msn[1] = sqrt(msnl2);

    msn1bp = msn[1];
    msn[2] = 1.0e+15;

    // Add radiative corrections to first gen. squarks

    if (isfrc == 1 && irge >= 2)
    {
        su_sqcr(alsewsb, m3, msu[1], &dmsu1);
        su_sqcr(alsewsb, m3, msu[2], &dmsu2);
        su_sqcr(alsewsb, m3, msd[1], &dmsd1);
        su_sqcr(alsewsb, m3, msd[2], &dmsd2);
        msu[1] = msu[1] + dmsu1;
        msu[2] = msu[2] + dmsu2;
        msd[1] = msd[1] + dmsd1;
        msd[2] = msd[2] + dmsd2;
    }

    //
    // Now the third generation sfermions:
    // stop masses/mixing
    // first some reinitializations:

    ifirst = 0;
    crll = 0.0;
    crrr = 0.0;
    crlr = 0.0;
    istflip = 0;

    // mb, mt, ml used in sfermion matrix elements should be running masses
    // at ewsb scale, including susy radiative corrections

    const double vd = sqrt(2 * pow(rmz, 2) / (pow(g1ewsb, 2) + pow(g2ewsb, 2)) / (1.0 + pow(tb, 2)));
    const double vu = vd * tb;
    rmb = ybewsb * vd;
    rmt = ytewsb * vu;
    const double rml = ytauewsb * vd;

    bool repeat;
    do
    {
        mstl2 = pow(mql, 2) + (0.50 - 2.0 / 3 * sw2ew) * pow(mz, 2) * cos(2 * b) + crll;
        mstr2 = pow(mur, 2) + 2.0 / 3 * sw2ew * pow(mz, 2) * cos(2 * b) + crrr;
        mlrt = at - mu / tb + crlr / rmt;

        delt = pow((mstl2 - mstr2), 2) + 4 * pow(rmt, 2) * pow(mlrt, 2);
        mst12 = pow(rmt, 2) + 0.50 * (mstl2 + mstr2 - sqrt(delt));
        mst22 = pow(rmt, 2) + 0.50 * (mstl2 + mstr2 + sqrt(delt));

        if (mst12 < 0.0)
        {
            //  tachyonic sfermion 1 mass
            mst[1] = 1.0;

            if (irge == irgmax)
                sterr = -1.0;
        }
        else
            mst[1] = sqrt(mst12);

        mst[2] = sqrt(mst22);
        thetout = atan(2 * rmt * mlrt / (mstl2 - mstr2)) / 2;

        if (ifirst == 1)
            mst1true = mst[1];
        if (ifirst == 2)
            mst2true = mst[2];

        if (ifirst == 3)
        {
            mst[1] = mst1true;
            mst[2] = mst2true;
        }

        ct = cos(thetout);
        st = sin(thetout);

        // Defining stop parameters at ewsb scale in bpmz conventions
        if (ifirst == 0)
        {
            mst1bp = sqrt(pow(ct, 2) * (pow(rmt, 2) + mstl2) + pow(st, 2) * (pow(rmt, 2) + mstr2) + 2 * ct * st * rmt * mlrt);
            mst2bp = sqrt(pow(st, 2) * (pow(rmt, 2) + mstl2) + pow(ct, 2) * (pow(rmt, 2) + mstr2) - 2 * ct * st * rmt * mlrt);

            if (isnan(mst1bp))
                mst1bp = 1.0; // Added protection
            if (isnan(mst2bp))
                mst2bp = 1.0;
            thetbp = thetout;
        }

        if (mstl2 > mstr2)
        {
            thetout = thetout + pi / 2;
            istflip = 1;
        }

        if (ifirst == 0)
        {
            // Save tree-level values for other uses:
            mst1 = mst[1];
            mst2 = mst[2];
            msttr1 = mst1;
            msttr2 = mst2;
            thettree = thetout;
        }

        // Adding rad. corr.
        repeat = (isfrc == 1 && irge >= 2 && ifirst < 3);
        if (repeat)
        {
            ifirst = ifirst + 1;

            // Calculating stop rad. corr with 3 different momenta scales:
            if (ifirst == 1)
                pscale = mst1;
            if (ifirst == 2)
                pscale = mst2;
            if (ifirst == 3)
                pscale = sqrt(mst1 * mst2);

            su_stopcr(pscale, mu, at, ab, m3, &crll, &crlr, &crrr);
        }
    } while (repeat);

    ifirst = 0;

    // Sbottom masses/mixing
    isbflip = 0;
    msbl2 = pow(mql, 2) + (-0.50 + 1.0 / 3 * sw2ew) * pow(mz, 2) * cos(2 * b);
    msbr2 = pow(mdr, 2) - 1.0 / 3 * sw2ew * pow(mz, 2) * cos(2 * b);
    double mlrb = ab - mu * tb;
    double delb = pow((msbl2 - msbr2), 2) + 4 * pow(rmb, 2) * pow(mlrb, 2);
    double msb12 = pow(rmb, 2) + 0.50 * (msbl2 + msbr2 - sqrt(delb));
    double msb22 = pow(rmb, 2) + 0.50 * (msbl2 + msbr2 + sqrt(delb));

    if (msb12 < 0.0)
    {
        // Tachyonic sfermion mass
        msb[1] = 1.0;
        if (irge == irgmax)
            sberr = -1.0;
    }
    else
        msb[1] = sqrt(msb12);

    msb[2] = sqrt(msb22);

    thebout = atan(2 * rmb * mlrb / (msbl2 - msbr2)) / 2;
    double cb = cos(thebout);
    double sb = sin(thebout);

    // Defining sbottom parameters at EWSB scale in bpmz conventions
    if (ifirst == 0)
    {
        msb1bp = sqrt(pow(cb, 2) * (pow(rmb, 2) + msbl2) + pow(sb, 2) * (pow(rmb, 2) + msbr2) + 2 * cb * sb * rmb * mlrb);
        msb2bp = sqrt(pow(sb, 2) * (pow(rmb, 2) + msbl2) + pow(cb, 2) * (pow(rmb, 2) + msbr2) - 2 * cb * sb * rmb * mlrb);
        if (isnan(msb1bp))
            msb1bp = 1.0; // Added protection
        if (isnan(msb2bp))
            msb2bp = 1.0;

        thebbp = thebout;
    }

    if (msbl2 > msbr2)
    {
        thebout = thebout + pi / 2;
        isbflip = 1;
    }
    double thebtree, msntau2, mlre, dele, mse12, mse22, sl;
    if (ifirst == 0)
    {
        // Save tree-level values for other uses:
        msb1 = msb[1];
        msb2 = msb[2];
        msbtr1 = msb1;
        msbtr2 = msb2;
        thebtree = thebout;
    }

    //
    // Add radiative corrections to sbottom  quarks
    double dmsb1, dmsb2;
    if (isfrc == 1 && irge >= 2)
    {
        su_sqcr(alsewsb, m3, msb[1], &dmsb1);
        su_sqcr(alsewsb, m3, msb[2], &dmsb2);

        msb[1] = msb[1] + dmsb1;
        msb[2] = msb[2] + dmsb2;
    }

    //
    // Stau masses/mixing

    msel2 = pow(mel, 2) + (-0.50 + sw2ew) * pow(mz, 2) * cos(2 * b);
    mser2 = pow(mer, 2) - sw2ew * pow(mz, 2) * cos(2 * b);
    msntau2 = pow(mel, 2) + 0.50 * pow(mz, 2) * cos(2 * b);
    mlre = al - mu * tb;
    dele = pow((msel2 - mser2), 2) + 4 * pow(rml, 2) * pow(mlre, 2);
    mse12 = pow(rml, 2) + 0.50 * (msel2 + mser2 - sqrt(dele));
    mse22 = pow(rml, 2) + 0.50 * (msel2 + mser2 + sqrt(dele));

    if (mse12 < 0.0)
    {
        // Tachyonic sfermion mass
        msl[1] = 1.0;
        if (irge == irgmax)
            stauerr = -1.0;
    }
    else
    {
        msl[1] = sqrt(mse12);
    }

    msl[2] = sqrt(mse22);
    thelout = atan(2 * rml * mlre / (msel2 - mser2)) / 2;
    const double cl = cos(thelout);
    sl = sin(thelout);

    if (msntau2 < 0.0)
    {
        stnuerr = -1.0;
        msn[3] = 1.0;
        if (irge == irgmax)
            return 0;
    }
    else
    {
        // Tau sneutrino:
        msn[3] = sqrt(msntau2);
    }

    msntau = msn[3];
    msntaubp = msn[3];
    msn[4] = 1.0e+15;
    // Defining stau parameters at ewsb scale in bpmz conventions

    if (ifirst == 0)
    {
        msta1bp = sqrt(pow(cl, 2) * (pow(rml, 2) + msel2) + pow(sl, 2) * (pow(rml, 2) + mser2) + 2 * cl * sl * rml * mlre);
        msta2bp = sqrt(pow(sl, 2) * (pow(rml, 2) + msel2) + pow(cl, 2) * (pow(rml, 2) + mser2) - 2 * cl * sl * rml * mlre);
        if (isnan(msta1bp))
            msta1bp = 1.0; // Added protection
        if (isnan(msta2bp))
            msta2bp = 1.0;
        thelbp = thelout;
    }

    if (msel2 > mser2)
        thelout = thelout + pi / 2;

    // nb: for convenience msn(1--4) contains:
    // msn_{e,mu}[1],msn_{e,mu}[2], msn_{tau}[1],msn_{tau}[2]

    mz = mzsave;
    mw = mwsave;

    msbtr1 = msb1;
    msbtr2 = msb2;
    msttr1 = mst1;
    msttr2 = mst2;

    return 0;
}


//
// Calculates radiative corrections to the two stop masses, including standard and susy-qcd corrections and the yukawa corrections.
//
// The input at the EWSB scale are, respectively: the strong coupling constant,
//																  the gluino mass,
//																  mu parameter,
//																  pseudoscalar higgs boson mass,
// 															  and trilinear couplings of the top and the bottom quarks.
// The outputs are the radiative corrections to the ll,lr,rr entries of the stop mass matrix.
//----------------------------------------------------------------------------------------------------------------------------

//
//	Precision Corrections in the minimal supersymmetric standard model
//		Damien M. Pierce, Jonathan A. Bagger, Konstaintin T. Matchev and Ren-Jie Zhang
//	arXiv:hep-ph/9606211v3
// ---------------------------------------------------------------------------------------------------------------------------

int su_stopcr(double pscale, double mu, double at, double ab, double m3, double *crll, double *crlr, double *crrr)
{
    // EWSB sfermion state; masses and angles use the same convention.
    const double msu1 = msu1bp;
    const double msu2 = msu2bp;
    const double msd1 = msd1bp;
    const double msd2 = msd2bp;
    const double mse1 = mse1bp;
    const double mse2 = mse2bp;
    const double msn1 = msn1bp;
    const double msntau = msntaubp;
    const double msta1 = msta1bp;
    const double msta2 = msta2bp;
    const double msb1 = msb1bp;
    const double msb2 = msb2bp;
    const double mst1 = mst1bp;
    const double mst2 = mst2bp;
    const double thet = thetbp;
    const double theb = thebbp;
    const double thel = thelbp;

    double yt = ytewsb;
    double yb = ybewsb;
    double gmc[3], gmn[5], antr[5], antl[5];
    double bntl[5], bntr[5], actl[3], actr[3], bctl[3], bctr[3], fttll[5], gttll[5];
    double fttlr[5], gttlr[5], fttrr[5], gttrr[5], fbtll[3], gbtll[3], fbtlr[3];
    double gbtlr[3], fbtrr[3], gbtrr[3];

    double pizz = pizzp;


    // fix ren. scale (used in b0 functions):
    if (kpole == 1)
        scale = sqrt(mst1 * mst2);

    if (mst1 == 0.0 || msb1 == 0.0)
        return 0;

    //   (nb protection: means mst1 or msb1 undefined yet)
    double sq2 = sqrt(2.0);
    double g = g2ewsb;
    double g1 = g1ewsb;
    double alphas = alsewsb;
    double cw = 1.0 / sqrt(1.0 + pow((g1ewsb / g2ewsb), 2));
    double sw = g1ewsb / g2ewsb * cw;
    double sw2 = pow(sw, 2);

    double vd2 = 2 * (pow(mz, 2) + pizz) / (pow(g1ewsb, 2) + pow(g2ewsb, 2)) / (1.0 + pow(tbeta, 2));
    double vu2 = vd2 * pow(tbeta, 2);
    const double vd = sqrt(vd2);
    const double vu = sqrt(vu2);
    double rmb = yb * vd;
    double rmt = yt * vu;

    double mc1 = dmc1;
    double mc2 = dmc2;
    double zero = 1.e-2;
    gmn[1] = fabs(dxmn[1]);
    gmn[2] = fabs(dxmn[2]);
    gmn[3] = fabs(dxmn[3]);
    gmn[4] = fabs(dxmn[4]);
    gmc[1] = mc1;
    gmc[2] = mc2;
    double alfa = alfarunpwsb;
    double mh = mhrunpwsb;
    double ml = mlrunpwsb;
    double ma = marunpwsb;
    double mch = mchrunpwsb;
    double mz = zm;
    double mw = wm;

    //   printf("\nAlpha : %e .................................................... ",alfa);

    double b = atan(tbeta);
    double cbeta2 = 1.0 / (1.0 + pow(tbeta, 2));
    double cbet = sqrt(cbeta2);
    double sbet = sqrt(1.0 - cbeta2);
    double sal = sin(alfa);
    double cal = cos(alfa);

    double ct = cos(thet);
    double st = sin(thet);
    double cb = cos(theb);
    double sb = sin(theb);
    double cta = cos(thel);
    double sta = sin(thel);

    //
    // Higgs couplings
    //-----------------------------------------------------------------------------------------------------------------

    //
    // Feynman rules associated with the CP-even-Higgs-sfermion-sfermion vertices
    //-----------------------------------------------------------------------------------------------------------------

    double s2tltl = -g * mz / cw * (.50 - 2 * sw2 / 3) * sbet + sq2 * yt * rmt; // D53 S2_uL_uL
    double s2trtr = -g * mz / cw * (2 * sw2 / 3) * sbet + sq2 * yt * rmt;       // D53 S2_uR_uR
    double s2tltr = yt / sq2 * at;                                              // D53 S2_uL_uR
    double s1tltl = g * mz / cw * (.50 - 2 * sw2 / 3) * cbet;                   // D53 S1_uL_uL
    double s1trtr = g * mz / cw * (2 * sw2 / 3) * cbet;                         // D53 S1_uR_uR
    double s1tltr = -yt / sq2 * mu;                                             // D53 S1_uL_uR

    double s2tlt1 = ct * s2tltl + st * s2tltr;  // D54
    double s2tlt2 = -st * s2tltl + ct * s2tltr; // D54
    double s2trt1 = ct * s2tltr + st * s2trtr;  // D54
    double s2trt2 = -st * s2tltr + ct * s2trtr; // D54
    double s1tlt1 = ct * s1tltl + st * s1tltr;  // D54
    double s1tlt2 = -st * s1tltl + ct * s1tltr; // D54
    double s1trt1 = ct * s1tltr + st * s1trtr;  // D54
    double s1trt2 = -st * s1tltr + ct * s1trtr; // D54

    double ghtlt1 = cal * s1tlt1 + sal * s2tlt1;  // D55
    double gltlt1 = -sal * s1tlt1 + cal * s2tlt1; // D55
    double ghtlt2 = cal * s1tlt2 + sal * s2tlt2;  // D55
    double gltlt2 = -sal * s1tlt2 + cal * s2tlt2; // D55	Rotating the basis
    double ghtrt1 = cal * s1trt1 + sal * s2trt1;  // D55
    double gltrt1 = -sal * s1trt1 + cal * s2trt1; // D55
    double ghtrt2 = cal * s1trt2 + sal * s2trt2;  // D55
    double gltrt2 = -sal * s1trt2 + cal * s2trt2; // D55

    double atltr = -yt / sq2 * (-mu * sbet - at * cbet); // D56
    double gtltr = +yt / sq2 * (-mu * cbet + at * sbet); // D56

    double gatlt1 = st * atltr;  //
    double gatlt2 = ct * atltr;  // These parts will  be required later
    double gatrt1 = -ct * atltr; //	for calculating top quark mass corrections
    double gatrt2 = st * atltr;  //

    double ggtlt1 = st * gtltr;  //
    double ggtlt2 = ct * gtltr;  // These parts will  be required later
    double ggtrt1 = -ct * gtltr; //	for calculating top quark mass corrections
    double ggtrt2 = st * gtltr;  //

    //
    // Feyman rules for the charged-Higgs-sfermion-sfermion vertices
    //-----------------------------------------------------------------------------------------------------------------

    double gctlbl = g * mw / sq2 * sin(2 * b) - yt * rmt * cbet - yb * rmb * sbet; // D57
    double gctrbr = -yt * rmb * cbet - yb * rmt * sbet;                            // D57
    double gctlbr = yb * (-mu * cbet - ab * sbet);                                 // D57
    double gctrbl = yt * (-mu * sbet - at * cbet);                                 // D57

    double ggtlbl = -g * mw / sq2 * cos(2 * b) - yt * rmt * sbet + yb * rmb * cbet; // D57
    double ggtrbr = 0.0;                                                            // D57
    double ggtlbr = yb * (-mu * sbet + ab * cbet);                                  // D57
    double ggtrbl = -yt * (-mu * cbet + at * sbet);                                 // D57

    double gctlb1 = cb * gctlbl + sb * gctlbr;  //	D58
    double gctlb2 = -sb * gctlbl + cb * gctlbr; //	D58	Left right rotation for the top and
    double gctrb1 = cb * gctrbl + sb * gctrbr;  //	D58	the bottom quark
    double gctrb2 = -sb * gctrbl + cb * gctrbr; //	D58

    double ggtlb1 = cb * ggtlbl + sb * ggtlbr;  //	D58	Left right rotation for the top and
    double ggtlb2 = -sb * ggtlbl + cb * ggtlbr; //	D58	the bottom quark
    double ggtrb1 = cb * ggtrbl + sb * ggtrbr;  //	D58
    double ggtrb2 = -sb * ggtrbl + cb * ggtrbr; //	D58

    //
    // Neutralino/chargino couplings:
    // Initiallize : D20, A8
    //-----------------------------------------------------------------------------------------------------------------

    double ap1tl = 0.0;
    double bp1tl = g1 / sqrt(2.0) * (1.0 / 3.0);
    double ap1tr = g1 / sqrt(2.0) * (-4.0 / 3.0);
    double bp1tr = 0.0;
    double ap2tl = 0.0;
    double bp2tl = sqrt(2.0) * g * (.50);
    double ap2tr = 0.0;
    double bp2tr = 0.0;
    double ap3tl = 0.0;
    double ap3tr = 0.0;
    double bp3tl = 0.0;
    double bp3tr = 0.0;
    double ap4tl = yt;
    double ap4tr = 0.0;
    double bp4tl = 0.0;
    double bp4tr = yt;
    double aw1tl = g;
    double bw1tl = 0.0;
    double aw1tr = 0.0;
    double bw1tr = 0.0;
    double aw2tl = 0.0;
    double bw2tl = -yb;
    double aw2tr = -yt;
    double bw2tr = 0.0;

    //
    // Calculate the coupling to the mass eigen states
    // Eq(D21), Eq(D22)
    //-----------------------------------------------------------------------------------------------------------------

    for (int i = 1; i <= 4; i++)
    {
        antr[i] = z[i][1] * ap1tr + z[i][2] * ap2tr + z[i][3] * ap3tr + z[i][4] * ap4tr;
        bntr[i] = z[i][1] * bp1tr + z[i][2] * bp2tr + z[i][3] * bp3tr + z[i][4] * bp4tr;
        antl[i] = z[i][1] * ap1tl + z[i][2] * ap2tl + z[i][3] * ap3tl + z[i][4] * ap4tl;
        bntl[i] = z[i][1] * bp1tl + z[i][2] * bp2tl + z[i][3] * bp3tl + z[i][4] * bp4tl;
    }

    for (int i = 1; i <= 2; i++)
    {
        actr[i] = v[i][1] * aw1tr + v[i][2] * aw2tr;
        bctr[i] = u[i][1] * bw1tr + u[i][2] * bw2tr;
        actl[i] = v[i][1] * aw1tl + v[i][2] * aw2tl;
        bctl[i] = u[i][1] * bw1tl + u[i][2] * bw2tl;
    }

    for (int i = 1; i <= 4; i++)
    {
        fttll[i] = antl[i] * antl[i] + bntl[i] * bntl[i];
        gttll[i] = bntl[i] * antl[i] + antl[i] * bntl[i];
        fttlr[i] = antl[i] * antr[i] + bntl[i] * bntr[i];
        gttlr[i] = bntl[i] * antr[i] + antl[i] * bntr[i];
        fttrr[i] = antr[i] * antr[i] + bntr[i] * bntr[i];
        gttrr[i] = bntr[i] * antr[i] + antr[i] * bntr[i];
    }

    for (int i = 1; i <= 2; i++)
    {
        fbtll[i] = actl[i] * actl[i] + bctl[i] * bctl[i];
        gbtll[i] = bctl[i] * actl[i] + actl[i] * bctl[i];
        fbtlr[i] = actl[i] * actr[i] + bctl[i] * bctr[i];
        gbtlr[i] = bctl[i] * actr[i] + actl[i] * bctr[i];
        fbtrr[i] = actr[i] * actr[i] + bctr[i] * bctr[i];
        gbtrr[i] = bctr[i] * actr[i] + actr[i] * bctr[i];
    }

    //
    // Chargino/Neutralino :
    //	Page : 43
    //--------------------------------------------------------------------------------------------------------------------

    //
    // Change in LL contribution:
    //--------------------------------------------------------------------------------------------------------------------

    //
    // First line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    double crllqcd = 0.0;
    crllqcd = crllqcd + pow(st, 2) * (creal(su_bf(pow(pscale, 2), mst2, zero)) + su_a(mst2));
    crllqcd = crllqcd + pow(ct, 2) * (creal(su_bf(pow(pscale, 2), mst1, zero)) + su_a(mst1));
    crllqcd = crllqcd + 2 * creal(su_bg(pow(pscale, 2), m3, rmt));
    crllqcd = 16 * pi * alphas / 3 * (crllqcd);


    //
    // Second line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------    
    double crllyuk = 0.0;
    crllyuk += +pow(yt, 2) * (pow(st, 2) * su_a(mst1) + pow(ct, 2) * su_a(mst2));
    crllyuk += +pow(yb, 2) * (pow(sb, 2) * su_a(msb1) + pow(cb, 2) * su_a(msb2));


    crllyuk += +0.50 * (pow(yt, 2) * pow(sal, 2) - pow(g, 2) * (.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) * (-cos(2 * alfa))) * su_a(mh);
    crllyuk += +0.50 * (pow(yt, 2) * pow(cal, 2) - pow(g, 2) * (.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) * (+cos(2 * alfa))) * su_a(ml);
    crllyuk += +0.50 * (pow(yt, 2) * pow(sbet, 2) - pow(g, 2) * (.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) * (-cos(2 * b))) * su_a(mz);
    crllyuk += +0.50 * (pow(yt, 2) * pow(cbet, 2) - pow(g, 2) * (.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) * (cos(2 * b))) * su_a(ma);

    crllyuk += +(pow(yb, 2) * pow(sbet, 2) + pow(g, 2) * ((.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) - .50) * (-cos(2 * b))) * su_a(mch);
    crllyuk += +(pow(yb, 2) * pow(cbet, 2) + pow(g, 2) * ((.50 - 2 * sw2 / 3) / 2.0 / pow(cw, 2) - .50) * (cos(2 * b))) * su_a(mw);

    //
    // 4th line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    crllyuk += +pow(ghtlt1, 2) * creal(su_b0(pow(pscale, 2), mh, mst1));
    crllyuk += +pow(ghtlt2, 2) * creal(su_b0(pow(pscale, 2), mh, mst2));
    crllyuk += +pow(gltlt1, 2) * creal(su_b0(pow(pscale, 2), ml, mst1));
    crllyuk += +pow(gltlt2, 2) * creal(su_b0(pow(pscale, 2), ml, mst2));
    crllyuk += +pow(ggtlt1, 2) * creal(su_b0(pow(pscale, 2), mz, mst1));
    crllyuk += +pow(ggtlt2, 2) * creal(su_b0(pow(pscale, 2), mz, mst2));
    crllyuk += +pow(gatlt1, 2) * creal(su_b0(pow(pscale, 2), ma, mst1));
    crllyuk += +pow(gatlt2, 2) * creal(su_b0(pow(pscale, 2), ma, mst2));

    crllyuk += +pow(gctlb1, 2) * creal(su_b0(pow(pscale, 2), mch, msb1));
    crllyuk += +pow(gctlb2, 2) * creal(su_b0(pow(pscale, 2), mch, msb2));
    crllyuk += +pow(ggtlb1, 2) * creal(su_b0(pow(pscale, 2), mw, msb1));
    crllyuk += +pow(ggtlb2, 2) * creal(su_b0(pow(pscale, 2), mw, msb2));



    //
    // 5th, 6th and 7th line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    double crllgau = 0.0;
    crllgau += 4 * pow(g, 2) / pow(cw, 2) * pow((.50 - 2 * sw2 / 3), 2) * su_a(mz) + 2 * pow(g, 2) * su_a(mw);
    crllgau += +pow((2 * g1 * cw / 3), 2) * (pow(ct, 2) * creal(su_bf(pow(pscale, 2), mst1, zero)) + pow(st, 2) * creal(su_bf(pow(pscale, 2), mst2, zero)));
    crllgau += +pow(g, 2) / pow(cw, 2) * pow((.50 - 2 * sw2 / 3), 2) * (pow(ct, 2) * creal(su_bf(pow(pscale, 2), mst1, mz)) + pow(st, 2) * creal(su_bf(pow(pscale, 2), mst2, mz)));
    crllgau += +0.5 * pow(g, 2) * (pow(cb, 2) * creal(su_bf(pow(pscale, 2), msb1, mw)) + pow(sb, 2) * creal(su_bf(pow(pscale, 2), msb2, mw)));  // Need to check this like. I think a factor of 2 missing
    crllgau += +pow(g, 2) / 4 * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2) + 2 * (pow(cb, 2) * su_a(msb1) + pow(sb, 2) * su_a(msb2)));

    //
    // 8th line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    double temp1;
    double crllhyp = 0.0;
    temp1 = 0.0;
    temp1 += +3.0 * (+.50) * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2));
    temp1 += +3.0 * (-.50) * (pow(cb, 2) * su_a(msb1) + pow(sb, 2) * su_a(msb2));
    temp1 += +(-.50) * (pow(cta, 2) * su_a(msta1) + pow(sta, 2) * su_a(msta2));
    temp1 += +6.0 * (+.50) * su_a(msu1) + 6.0 * (-.50) * su_a(msd1);
    temp1 += +2.0 * (-.50) * su_a(mse1);
    temp1 += +2.0 * (.50) * su_a(msn1) + (.50) * su_a(msntau);

    crllhyp += pow(g, 2) * 0.50 * temp1;
    crllhyp += +pow(g1, 2) / 4 * pow((1.0 / 3.0), 2) * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2));

    //
    // 9th line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------    

    temp1 = 0.0;
    temp1 += 3.0 * (1.0 / 3.0) * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2));
    temp1 += +3.0 * (1.0 / 3.0) * (pow(cb, 2) * su_a(msb1) + pow(sb, 2) * su_a(msb2));
    temp1 += +(-1.0) * (pow(cta, 2) * su_a(msta1) + pow(sta, 2) * su_a(msta2));
    temp1 += +6.0 * (1.0 / 3.0) * su_a(msu1) + 6.0 * (1.0 / 3.0) * su_a(msd1);
    temp1 += +2.0 * (-1.0) * su_a(mse1);
    temp1 += +2.0 * (-1.0) * su_a(msn1) + (-1.0) * su_a(msntau);
    crllhyp += +pow(g1, 2) / 4 * (1.0 / 3.0) * temp1;
    

    temp1 = 0.0;
    temp1 += 3.0 * (-4.0 / 3.0) * (pow(st, 2) * su_a(mst1) + pow(ct, 2) * su_a(mst2));
    temp1 += +3.0 * (2.0 / 3.0) * (pow(sb, 2) * su_a(msb1) + pow(cb, 2) * su_a(msb2));
    temp1 += +(2.0) * (pow(sta, 2) * su_a(msta1) + pow(cta, 2) * su_a(msta2));
    temp1 += +6.0 * (-4.0 / 3.0) * su_a(msu2) + 6.0 * (2.0 / 3.0) * su_a(msd2);
    temp1 += +2.0 * (2.0) * su_a(mse2);
    crllhyp += +pow(g1, 2) / 4 * (1.0 / 3.0) * temp1;

    //
    // Second Last line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    double crllnino = 0.0;
    for (int i = 1; i <= 4; i++)
        crllnino = crllnino + fttll[i] * creal(su_bg(pow(pscale, 2), gmn[i], rmt)) - 2.0 * rmt * dxmn[i] * gttll[i] * creal(su_b0(pow(pscale, 2), gmn[i], rmt));


    //
    // Last line of Eq D47 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------

    double crllcino = 0.0;
    for (int i = 1; i <= 2; i++)
        crllcino = crllcino + fbtll[i] * creal(su_bg(pow(pscale, 2), gmc[i], rmb)) - 2.0 * rmb * gmc[i] * gbtll[i] * creal(su_b0(pow(pscale, 2), gmc[i], rmb));

    *crll = -cpi * (crllqcd + crllyuk + crllgau + crllhyp + crllnino + crllcino);

    //
    // Change in RR contribution:
    //--------------------------------------------------------------------------------------------------------------------

    //
    // First line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------
    
    double crrrqcd = 0.0;
    temp1 = 0.0;
    temp1 += 2 * creal(su_bg(pow(pscale, 2), m3, rmt));
    temp1 += +pow(st, 2) * (creal(su_bf(pow(pscale, 2), mst1, zero)) + su_a(mst1));
    temp1 += +pow(ct, 2) * (creal(su_bf(pow(pscale, 2), mst2, zero)) + su_a(mst2));
    crrrqcd += 16 * pi * alphas / 3 * temp1;


    //
    // Second line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------
    double crrryuk = 0.0;
    crrryuk += +pow(yt, 2) * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2));
    crrryuk += +pow(yt, 2) * (pow(cb, 2) * su_a(msb1) + pow(sb, 2) * su_a(msb2));

    //
    // 3rd line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------
    crrryuk += +0.50 * (pow(yt, 2) * pow(sal, 2) - pow(g, 2) * (2 * sw2 / 3) / 2.0 / pow(cw, 2) * (-cos(2 * alfa))) * su_a(mh);
    crrryuk += +0.50 * (pow(yt, 2) * pow(cal, 2) - pow(g, 2) * (2 * sw2 / 3) / 2.0 / pow(cw, 2) * (+cos(2 * alfa))) * su_a(ml);
    crrryuk += +0.50 * (pow(yt, 2) * pow(sbet, 2) - pow(g, 2) * (2 * sw2 / 3) / 2.0 / pow(cw, 2) * (-cos(2 * b))) * su_a(mz);
    crrryuk += +0.50 * (pow(yt, 2) * pow(cbet, 2) - pow(g, 2) * (2 * sw2 / 3) / 2.0 / pow(cw, 2) * (cos(2 * b))) * su_a(ma);
    crrryuk += +(pow(yt, 2) * pow(cbet, 2) + pow(g, 2) * ((2 * sw2 / 3) / 2.0 / pow(cw, 2)) * (-cos(2 * b))) * su_a(mch);
    crrryuk += +(pow(yt, 2) * pow(sbet, 2) + pow(g, 2) * ((2 * sw2 / 3) / 2.0 / pow(cw, 2)) * (cos(2 * b))) * su_a(mw);

    //
    // 4th line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------
    crrryuk += +pow(ghtrt1, 2) * creal(su_b0(pow(pscale, 2), mh, mst1));
    crrryuk += +pow(ghtrt2, 2) * creal(su_b0(pow(pscale, 2), mh, mst2));
    crrryuk += +pow(gltrt1, 2) * creal(su_b0(pow(pscale, 2), ml, mst1));
    crrryuk += +pow(gltrt2, 2) * creal(su_b0(pow(pscale, 2), ml, mst2));
    crrryuk += +pow(ggtrt1, 2) * creal(su_b0(pow(pscale, 2), mz, mst1));
    crrryuk += +pow(ggtrt2, 2) * creal(su_b0(pow(pscale, 2), mz, mst2));
    crrryuk += +pow(gatrt1, 2) * creal(su_b0(pow(pscale, 2), ma, mst1));
    crrryuk += +pow(gatrt2, 2) * creal(su_b0(pow(pscale, 2), ma, mst2));
    crrryuk += +pow(gctrb1, 2) * creal(su_b0(pow(pscale, 2), mch, msb1));
    crrryuk += +pow(gctrb2, 2) * creal(su_b0(pow(pscale, 2), mch, msb2));
    crrryuk += +pow(ggtrb1, 2) * creal(su_b0(pow(pscale, 2), mw, msb1));
    crrryuk += +pow(ggtrb2, 2) * creal(su_b0(pow(pscale, 2), mw, msb2));

    //
    // 5th and 6th line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------
    double crrrgau = 0;
    crrrgau += 4 * pow(g, 2) / pow(cw, 2) * pow((2 * sw2 / 3), 2) * su_a(mz);
    crrrgau += +pow((2 * g1 * cw / 3), 2) * (pow(st, 2) * creal(su_bf(pow(pscale, 2), mst1, zero)) + pow(ct, 2) * creal(su_bf(pow(pscale, 2), mst2, zero)));
    crrrgau += +pow(g, 2) / pow(cw, 2) * pow((2 * sw2 / 3), 2) * (pow(st, 2) * creal(su_bf(pow(pscale, 2), mst1, mz)) + pow(ct, 2) * creal(su_bf(pow(pscale, 2), mst2, mz)));

    //
    // 7th line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------    
    double crrrhyp = 0.0;
    crrrhyp += pow(g1, 2) / 4 * pow(-4.0 / 3.0, 2) * (pow(st, 2) * su_a(mst1) + pow(ct, 2) * su_a(mst2));

    //
    // 8th line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------       
    temp1 = 0.0;
    temp1 += +3.0 * (1.0 / 3.0) * (pow(ct, 2) * su_a(mst1) + pow(st, 2) * su_a(mst2));
    temp1 += +3.0 * (1.0 / 3.0) * (pow(cb, 2) * su_a(msb1) + pow(sb, 2) * su_a(msb2));
    temp1 += +(-1.0) * (pow(cta, 2) * su_a(msta1) + pow(sta, 2) * su_a(msta2));
    temp1 += +6.0 * (1.0 / 3.0) * su_a(msu1) + 6.0 * (1.0 / 3.0) * su_a(msd1);
    temp1 += +2.0 * (-1.0) * su_a(mse1);
    temp1 += +2.0 * (-1.0) * su_a(msn1) + (-1.0) * su_a(msntau);
    crrrhyp += +pow(g1, 2) / 4 * (-4.0 / 3.0) * temp1;
    temp1 = 0.0;
    temp1 += +3.0 * (-4.0 / 3.0) * (pow(st, 2) * su_a(mst1) + pow(ct, 2) * su_a(mst2));
    temp1 += +3.0 * (2.0 / 3.0) * (pow(sb, 2) * su_a(msb1) + pow(cb, 2) * su_a(msb2));
    temp1 += +(2.0) * (pow(sta, 2) * su_a(msta1) + pow(cta, 2) * su_a(msta2));
    temp1 += +6.e0 * (-4.0 / 3.0) * su_a(msu2) + 6.e0 * (2.0 / 3.0) * su_a(msd2);
    temp1 += +2.0 * (2.0) * su_a(mse2);
    crrrhyp += +pow(g1, 2) / 4 * (1.0 / 3.0) * temp1;

    //
    // Second Last line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------    
    double crrrnino = 0.0;
    for (int i = 1; i <= 4; i++)
        crrrnino = crrrnino + fttrr[i] * creal(su_bg(pow(pscale, 2), gmn[i], rmt)) - 2.0 * rmt * dxmn[i] * gttrr[i] * creal(su_b0(pow(pscale, 2), gmn[i], rmt));

    
    //
    // Last line of Eq D48 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------    
    double crrrcino = 0.0;
    for (int i = 1; i <= 2; i++)
        crrrcino = crrrcino + fbtrr[i] * creal(su_bg(pow(pscale, 2), gmc[i], rmb)) - 2.0 * rmb * gmc[i] * gbtrr[i] * creal(su_b0(pow(pscale, 2), gmc[i], rmb));

    *crrr = -cpi * (crrrqcd + crrryuk + crrrgau + crrrhyp + crrrnino + crrrcino);

    //
    // Change in LR contribution:
    //--------------------------------------------------------------------------------------------------------------------

    //
    // First line of Eq D49 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------       
    double crlrqcd = 0.0;
    temp1 = 0.0;
    temp1 += 4 * rmt * m3 * creal(su_b0(pow(pscale, 2), m3, rmt));
    temp1 += +ct * st * (creal(su_bf(pow(pscale, 2), mst1, zero)) - su_a(mst1) - creal(su_bf(pow(pscale, 2), mst2, zero)) + su_a(mst2));
    crlrqcd += 16 * pi * alphas / 3 * temp1;

    //
    // Second line of Eq D49 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------       
    double crlryuk = 0.0;
    crlryuk += 3 * pow(yt, 2) * st * ct * (su_a(mst1) - su_a(mst2));
    crlryuk += +ghtlt1 * ghtrt1 * creal(su_b0(pow(pscale, 2), mh, mst1));
    crlryuk += +ghtlt2 * ghtrt2 * creal(su_b0(pow(pscale, 2), mh, mst2));
    crlryuk += +gltlt1 * gltrt1 * creal(su_b0(pow(pscale, 2), ml, mst1));
    crlryuk += +gltlt2 * gltrt2 * creal(su_b0(pow(pscale, 2), ml, mst2));
    crlryuk += +ggtlt1 * ggtrt1 * creal(su_b0(pow(pscale, 2), mz, mst1));
    crlryuk += +ggtlt2 * ggtrt2 * creal(su_b0(pow(pscale, 2), mz, mst2));
    crlryuk += +gatlt1 * gatrt1 * creal(su_b0(pow(pscale, 2), ma, mst1));
    crlryuk += +gatlt2 * gatrt2 * creal(su_b0(pow(pscale, 2), ma, mst2));
    crlryuk += +gctlb1 * gctrb1 * creal(su_b0(pow(pscale, 2), mch, msb1));
    crlryuk += +gctlb2 * gctrb2 * creal(su_b0(pow(pscale, 2), mch, msb2));
    crlryuk += +ggtlb1 * ggtrb1 * creal(su_b0(pow(pscale, 2), mw, msb1));
    crlryuk += +ggtlb2 * ggtrb2 * creal(su_b0(pow(pscale, 2), mw, msb2));

    double crlrgau = 0.0;
    crlrgau += pow((2 * g1 * cw / 3), 2) * ct * st * (creal(su_bf(pow(pscale, 2), mst1, zero)) - creal(su_bf(pow(pscale, 2), mst2, zero)));
    crlrgau += -pow(g, 2) / pow(cw, 2) * (.50 - 2 * sw2 / 3) * (2 * sw2 / 3) * st * ct * (creal(su_bf(pow(pscale, 2), mst1, mz)) - creal(su_bf(pow(pscale, 2), mst2, mz)));

    double crlrhyp = pow(g1, 2) / 4 * (1.0 / 3.0) * (-4.0 / 3.0) * st * ct * (su_a(mst1) - su_a(mst2));

    //
    // Second Last line of Eq D49 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------      
    double crlrnino = 0.0;
    for (int i = 1; i <= 4; i++)
        crlrnino = crlrnino + fttlr[i] * creal(su_bg(pow(pscale, 2), gmn[i], rmt)) - 2.0 * rmt * dxmn[i] * gttlr[i] * creal(su_b0(pow(pscale, 2), gmn[i], rmt));

    //
    // Last line of Eq D49 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------------------------------          
    double crlrcino = 0.0;
    for (int i = 1; i <= 2; i++)
        crlrcino = crlrcino + fbtlr[i] * creal(su_bg(pow(pscale, 2), gmc[i], rmb)) - 2.0 * rmb * gmc[i] * gbtlr[i] * creal(su_b0(pow(pscale, 2), gmc[i], rmb));

    *crlr = -cpi * (crlrqcd + crlryuk + crlrgau + crlrhyp + crlrnino + crlrcino);

    return 0;
}



//
// Calculates the qcd (standard+susy) correction to Squark (except stop) masses.
//
//	The input are: the strong coupling constant alphas,
//						the gluino and tree-level squark masses
//	The output is: the correction to the squark mass dmsquark.
//
//	p.s.squark mixing and yukawa's are neglected.
// ---------------------------------------------------------------------------------------------------------------------------

//
//	Precision Corrections in the minimal supersymmetric standard model
//		Damien M. Pierce, Jonathan A. Bagger, Konstaintin T. Matchev and Ren-Jie Zhang
//	arXiv:hep-ph/9606211v3        ..  Eq(33) & Eq(34)
// ---------------------------------------------------------------------------------------------------------------------------

void su_sqcr(double alphas, double mgluino, double msquark, double *dmsquark)
{

    // Use the shared renormalization scale, matching Fortran /SU_renscale/.
    if (kpole == 1)
        scale = sqrt(msttr1 * msttr2);

    double corr;
    double x = pow(mgluino / msquark, 2);
    double corr2 = 2 * alphas / pi / 3 * (1.0 + 3 * x + pow((x - 1.0), 2) * log(fabs(x - 1.0)) - pow(x, 2) * log(x) + 4 * x * log(scale / msquark));
    if (corr2 > -1.0)
    {
        corr = sqrt(1.0 + corr2) - 1.0;
        *dmsquark = msquark * corr;
    }
    else
    {
        *dmsquark = 0.0;
        tachsqrc = -1.0; // Tachionic state
    }
}


//
//  calculates the sfermion masses and the mixing angles at scale=mz
//  for the 3d generation sfermions in the bpmz conventions.
// -------------------------------------------------------------------------------------------------------

void su_sfbpmz(double pizz, double mql, double mur, double mdr, double mel, double mer, double mql1, double mur1, double mdr1, double mel1, double mer1, double al, double at, double ab, double mu, double b_mz, double tb, double rmtau, double rmb, double rmt)
{
    double calculated_mst1, calculated_mst2;

    errma2z = 0.0;
    double b_new = atan(tb);
    double cw = sqrt(1.0 - sw2);
    double rmz = sqrt(pow(mz, 2) + pizz);
    double rmw = cw * rmz;
    double mzsave = mz;
    double mwsave = mw;
    mz = rmz;
    mw = rmw;
    double mz2 = pow(mz, 2);
    double ma2;
    double running_ma;

    if (ipolemz == 0)
    { // running higgs masses in loops at mz
        ma2 = mu * b_mz / sin(b_new) / cos(b_new);
        if (ma2 < 0.0 && irge < irgmax)
            ma2 = 0.10; // temp protection
        if (ma2 < 0.0)
            errma2z = -1.0; // final ma2<0->error flag
        running_ma = sqrt(fabs(ma2));
    }
    else if (ipolemz == 1)
    { // pole higgs masses in loops at mz
        ma2 = pow(mapole, 2);
        running_ma = sqrt(fabs(ma2));
    }

    marunz = running_ma;
    mchrunz = sqrt(fabs(ma2 + pow(mw, 2)));
    double mhht2 = 1.0 / 2 * (ma2 + mz2 + sqrt(pow(ma2 + mz2, 2) - pow(2 * running_ma * mz * cos(2.0 * b_new), 2)));
    double mht2 = 1.0 / 2 * (ma2 + mz2 - sqrt(pow(ma2 + mz2, 2) - pow(2 * running_ma * mz * cos(2.0 * b_new), 2)));
    mhrunz = sqrt(fabs(mhht2));
    mlrunz = sqrt(fabs(mht2));

    //	pi = 4*atan(1.0);

    double s2alt = -(ma2 + mz2) * sin(2.0 * b_new);
    double c2alt = -(ma2 - mz2) * cos(2.0 * b_new);
    double t2alt = s2alt / c2alt;

    if (c2alt > 0)
        alpharunz = 0.50 * atan(t2alt);
    else if (c2alt < 0)
        alpharunz = 0.50 * atan(t2alt) - pi / 2.0;
    else
        alpharunz = -pi / 4.0;


    // first two generations:  no mixing included
    // up squarks:

    double mstl2 = pow(mql1, 2) + (0.50 - 2.0 / 3.0 * sw2) * pow(mz, 2) * cos(2.0 * b_new);
    double mstr2 = pow(mur1, 2) + 2.0 / 3.0 * sw2 * pow(mz, 2) * cos(2.0 * b_new);

    msu1sfbp = sqrt(mstl2);
    msu2sfbp = sqrt(mstr2);

    // down squarks
    double msbl2 = pow(mql1, 2) + (-0.50 + 1.0 / 3.0 * sw2) * pow(mz, 2) * cos(2.0 * b_new);
    double msbr2 = pow(mdr1, 2) - 1.0 / 3.0 * sw2 * pow(mz, 2) * cos(2.0 * b_new);
    msd1sfbp = sqrt(msbl2);
    msd2sfbp = sqrt(msbr2);

    // sleptons
    double msel2 = pow(mel1, 2) + (-0.50 + sw2) * pow(mz, 2) * cos(2.0 * b_new);
    double mser2 = pow(mer1, 2) - sw2 * pow(mz, 2) * cos(2.0 * b_new);
    double msnl2 = pow(mel1, 2) + 0.50 * pow(mz, 2) * cos(2.0 * b_new);
    mse1sfbp = sqrt(msel2);
    mse2sfbp = sqrt(mser2);
    msn1sfbp = sqrt(msnl2);

    // stop parameters
    mstl2 = pow(mql, 2) + (0.50 - 2.0 / 3 * sw2) * pow(mz, 2) * cos(2 * b_new);
    mstr2 = pow(mur, 2) + 2.0 / 3 * sw2 * pow(mz, 2) * cos(2 * b_new);
    double mlrt = at - mu / tb;
    thetsfbp = atan(2 * rmt * mlrt / (mstl2 - mstr2)) / 2;
    double ct = cos(thetsfbp);
    double st = sin(thetsfbp);
    calculated_mst1 = sqrt(pow(ct, 2) * (pow(rmt, 2) + mstl2) + pow(st, 2) * (pow(rmt, 2) + mstr2) + 2 * ct * st * rmt * mlrt);
    calculated_mst2 = sqrt(pow(st, 2) * (pow(rmt, 2) + mstl2) + pow(ct, 2) * (pow(rmt, 2) + mstr2) - 2 * ct * st * rmt * mlrt);

    //	printf("\n          .                   .                 %e %e %e %e",rmt,mlrt,mstl2,mstr2);

    if (isnan(calculated_mst1)) //!!added protection
    {
        calculated_mst1 = 92.0;
        if (irge == irgmax)
            sterr = -1.0;
    }

    if (isnan(calculated_mst2))
    {
        calculated_mst2 = 92.0;
        if (irge == irgmax)
            sterr = -1.0;
    }

    // sbottom parameters:

    msbl2 = pow(mql, 2) + (-0.50 + 1.0 / 3 * sw2) * pow(mz, 2) * cos(2 * b_new);
    msbr2 = pow(mdr, 2) - 1.0 / 3 * sw2 * pow(mz, 2) * cos(2 * b_new);
    double mlrb = ab - mu * tb;
    thebsfbp = atan(2 * rmb * mlrb / (msbl2 - msbr2)) / 2;
    double cb = cos(thebsfbp);
    double sb = sin(thebsfbp);
    double calculated_msb1 = sqrt(pow(cb, 2) * (pow(rmb, 2) + msbl2) + pow(sb, 2) * (pow(rmb, 2) + msbr2) + 2 * cb * sb * rmb * mlrb);
    double calculated_msb2 = sqrt(pow(sb, 2) * (pow(rmb, 2) + msbl2) + pow(cb, 2) * (pow(rmb, 2) + msbr2) - 2 * cb * sb * rmb * mlrb);

    //	printf("\n\n............................. %e %e\n\n",msb1sfbp,msb2sfbp);

    if (isnan(calculated_msb1))
    {
        calculated_msb1 = 92.0;
        if (irge == irgmax)
            sberr = -1.0;
    }

    if (isnan(calculated_msb2))
    {
        calculated_msb2 = 92.0;
        if (irge == irgmax)
            sberr = -1.0;
    }

    //
    //  stau parameters
    //

    msel2 = pow(mel, 2) + (-0.50 + sw2) * pow(mz, 2) * cos(2 * b_new);
    mser2 = pow(mer, 2) - sw2 * pow(mz, 2) * cos(2 * b_new);
    double msntau2 = pow(mel, 2) + 0.50 * pow(mz, 2) * cos(2 * b_new);
    double mlre = al - mu * tb;
    thelsfbp = atan(2 * rmtau * mlre / (msel2 - mser2)) / 2;
    const double cl = cos(thelsfbp);
    double sl = sin(thelsfbp);
    msta1sfbp = sqrt(pow(cl, 2) * (pow(rmtau, 2) + msel2) + pow(sl, 2) * (pow(rmtau, 2) + mser2) + 2 * cl * sl * rmtau * mlre);
    msta2sfbp = sqrt(pow(sl, 2) * (pow(rmtau, 2) + msel2) + pow(cl, 2) * (pow(rmtau, 2) + mser2) - 2 * cl * sl * rmtau * mlre);

    if (isnan(msta1sfbp))
    { // !!added protection
        msta1sfbp = 92.0;
        if (irge == irgmax)
            stauerr = -1.0;
    }

    if (isnan(msta2sfbp))
    {
        msta2sfbp = 92.0;
        if (irge == irgmax)
            stauerr = -1.0;
    }

    //   tau sneutrino:
    msntausfbp = sqrt(msntau2);
    // Publish protected MZ stop/sbottom masses.
    mst1sfbp = calculated_mst1;
    mst2sfbp = calculated_mst2;
    msb1sfbp = calculated_msb1;
    msb2sfbp = calculated_msb2;

    mz = mzsave;
    mw = mwsave;

    hml = mlrunz;
    hmh = mhrunz;
    hma = marunz;
    hmch = mchrunz;
    halfa = alpharunz; // SU_higgsrunz
}


