#include <stdio.h>
#include <math.h>
#include "ewsb.h"
#include "variables.h"
#include "loop_integrals.h"




//
// The main subroutine for the EWSB and calculates the tadpole corrections to the higgs mass terms squared.
//
//	The input are:
// 	q2: 				the scale at which ewsb is supposed to happen,
// 	mu: 				the higgsino parameter mu ar ewsb scale
// 	at,ab,al: 		the third generation trilinear couplings at ewsb scale
// 	ytau, yt, yb: 	the yukawa couplings (at ewsb scale)
// 	msta1,msta2,msb1,msb2,mst1,mst2,..,thet,theb,thel: masses and mixing of tau,b,top,.. etc sfermions at EWSB scale
//							(Input via global variables)
// 	Other important input parameters, such as the higgs, chargino, neutralino masses and couplings as well as SM
//		parameters are called via commons.
//
// The output are :
//	 	dvdvd2, dvdvu2, which are (up to some appropriate overall constants) the derivatives of the full one-loop scalar
//		potential including the contributions of all SM and susy particles a la pbmz (hep-ph/9606211).
//		Another output is pizz which allow to calculated the rc to pow(mz,2).
//
// The consistency of the EWSB mechanism is performed by the main program
// -------------------------------------------------------------------------------------------------------------------------------------

void su_vloop2(double q2, double mu, double at, double ab, double al, double *dvdvd2, double *dvdvu2, double *pizz1)
{
    // EWSB sfermion state; masses and angles use the same convention.
    const double msu1 = msu1bp;
    const double msu2 = msu2bp;
    const double msd1 = msd1bp;
    const double msd2 = msd2bp;
    const double mse1 = mse1bp;
    const double mse2 = mse2bp;
    const double msntau = msntaubp;
    const double msb1 = msb1bp;
    const double msb2 = msb2bp;
    const double thet = thetbp;
    const double theb = thebbp;
    const double thel = thelbp;

    double pizz = *pizz1;
    scale = sqrt(q2);                                                                   // Basic parameters and definitions used:
    double g = g2ewsb;

    mz = zm;
    mw = wm;

    //
    // Defining s^2_w at EWSB scale:
    //----------------------------------------------------------------------------------------------------------------------------

    double cw = 1.0 / sqrt(1.0 + pow((g1ewsb / g2ewsb), 2));
    double sw = g1ewsb / g2ewsb * cw;
    double sw2 = pow(sw, 2);
    double cw2 = pow(cw, 2);
    double alph = pow((g * sw), 2) / (4 * pi);

    //
    // Defining mtau,mb,mt running masses at EWSB scale:
    //----------------------------------------------------------------------------------------------------------------------------

    if (isnan(pizz) || pow(mz, 2) + pizz <= 0.0) // Protection from imagionary masses
    {
        pizz = 0.0;

        if (irge == irgmax)
            inonpert = -1;
    }

    double vd2 = 2 * (pow(mz, 2) + pizz) / (pow(g1ewsb, 2) + pow(g2ewsb, 2)) / (1.0 + pow(tbeta, 2));
    double rmz = sqrt(pow(mz, 2) + pizz);
    double vu2 = vd2 * pow(tbeta, 2);
    double vd = sqrt(vd2);
    double vu = sqrt(vu2);

    double rmtau = ytauewsb * vd;
    double rmb = ybewsb * vd;
    double rmt = ytewsb * vu;

    double rmw = rmz * cw;
    double mzsave = mz;
    double mwsave = mw;
    mz = rmz;
    mw = rmw;

    //
    // Left-Right mixing : Top, Bottom, Tau
    //----------------------------------------------------------------------------------------------------------------------------
    // thet = thetbp;
    // theb = thebbp;
    // thel = thelbp;

    double ct = cos(thetbp);
    double st = sin(thetbp);
    double cb = cos(thebbp);
    double sb = sin(thebbp);
    double cta = cos(thelbp);
    double sta = sin(thelbp);

    const double beta = atan(tbeta);
    double cbeta2 = 1.0 / (1.0 + pow(tbeta, 2));
    double cbet = sqrt(cbeta2);
    double sbet = sqrt(1.0 - cbeta2);
    double c2b = 2 * cbeta2 - 1.0;
    double ma = ama0;
    double alfasave = alfa;                                                                     //  	 alfa running
    alfa = 0.5 * atan(tan(2.0 * beta) * (pow(ma, 2) + pow(mz, 2)) / (pow(ma, 2) - pow(mz, 2))); //	... Eq(A15)


    if (cos(2.0 * beta) * (pow(ma, 2) - pow(mz, 2)) > 0)
        alfa = alfa - pi / 2.0;

    double sal = sin(alfa);
    double cal = cos(alfa);
    double s2a = 2 * sal * cal;
    double tm = rmt;
    double bm = rmb;
    double taum = rmtau;

    //
    // yt, yb, ytau at EWSB scale are taken from global variables
    // Here the relevant sfermion couplings contributions (Feyman rules) are calculated:
    //----------------------------------------------------------------------------------------------------------------------------

    double sq2 = sqrt(2.0);
    double yb = ybewsb;
    double yt = ytewsb;
    double ytau = ytauewsb;

    // 
    // gdl = -1/2   -  -1/3 sw2
    // gdr =  0     -   1/3 sw2
    // gul =  1/2   -   2/3 sw2
    // gur =  0     -  -2/3 sw2
    // gel = -1/2   -  -1   sw2
    // ger =  0     -   1   sw2
    // gnl =  1/2   -   0   sw2
    //
    // Eq(A7), Eq(A8)
    //-------------------------------------------------------------------------------------------------------------------------------

    double s1blbl = g * mz / cw * (-.50 + sw2 / 3) * cbet + sq2 * yb * bm; // Eq(D53)
    double s1brbr = g * mz / cw * (-sw2 / 3) * cbet + sq2 * yb * bm;       // Eq(D53)
    double s1blbr = yb / sq2 * ab;                                         // Eq(D53)
    double s2blbl = -g * mz / cw * (-.50 + sw2 / 3) * sbet;                // Eq(D53)
    double s2brbr = -g * mz / cw * (-sw2 / 3) * sbet;                      // Eq(D53)
    double s2blbr = -yb / sq2 * mu;                                        // Eq(D53)

    double gs1d1d1 = g * mz / cw * (-.50 + sw2 / 3) * cbet;  // Eq(D53)
    double gs1d2d2 = g * mz / cw * (-sw2 / 3) * cbet;        // Eq(D53)
    double gs2d1d1 = -g * mz / cw * (-.50 + sw2 / 3) * sbet; // Eq(D53)
    double gs2d2d2 = -g * mz / cw * (-sw2 / 3) * sbet;       // Eq(D53)

    double s1taull = g * mz / cw * (-.50 + sw2) * cbet + sq2 * ytau * taum; // Eq(D53)
    double s1taurr = g * mz / cw * (-sw2) * cbet + sq2 * ytau * taum;       // Eq(D53)
    double s1taulr = ytau / sq2 * al;                                       // Eq(D53)
    double s2taull = -g * mz / cw * (-.50 + sw2) * sbet;                    // Eq(D53)
    double s2taurr = -g * mz / cw * (-sw2) * sbet;                          // Eq(D53)
    double s2taulr = -ytau / sq2 * mu;                                      // Eq(D53)

    double gs1e1e1 = g * mz / cw * (-.50 + sw2) * cbet;  // Eq(D53)
    double gs1e2e2 = g * mz / cw * (-sw2) * cbet;        // Eq(D53)
    double gs2e1e1 = -g * mz / cw * (-.50 + sw2) * sbet; // Eq(D53)
    double gs2e2e2 = -g * mz / cw * (-sw2) * sbet;       // Eq(D53)

    double s2tltl = -g * mz / cw * (.50 - 2 * sw2 / 3) * sbet + sq2 * yt * tm; // Eq(D53)
    double s2trtr = -g * mz / cw * (2 * sw2 / 3) * sbet + sq2 * yt * tm;       // Eq(D53)
    double s2tltr = yt / sq2 * at;                                             // Eq(D53)
    double s1tltl = g * mz / cw * (.50 - 2 * sw2 / 3) * cbet;                  // Eq(D53)
    double s1trtr = g * mz / cw * (2 * sw2 / 3) * cbet;                        // Eq(D53)
    double s1tltr = -yt / sq2 * mu;                                            // Eq(D53)

    double gs2u1u1 = -g * mz / cw * (.50 - 2 * sw2 / 3) * sbet; // Eq(D53)
    double gs2u2u2 = -g * mz / cw * (2 * sw2 / 3) * sbet;       // Eq(D53)
    double gs1u1u1 = g * mz / cw * (.50 - 2 * sw2 / 3) * cbet;  // Eq(D53)
    double gs1u2u2 = g * mz / cw * (2 * sw2 / 3) * cbet;        // Eq(D53)

    double gs2n1n1 = -g * mz / cw * (.50) * sbet; // Eq(D53)
    double gs1n1n1 = g * mz / cw * (.50) * cbet;  // Eq(D53)

    //
    // Change of Basis         .. Eq(D54)
    //----------------------------------------------------------------------------------------------------------------------------

    double gs1b1b1 = pow(cb, 2) * s1blbl + 2 * cb * sb * s1blbr + pow(sb, 2) * s1brbr;
    double gs1b2b2 = pow(sb, 2) * s1blbl - 2 * cb * sb * s1blbr + pow(cb, 2) * s1brbr;
    double gs2b1b1 = pow(cb, 2) * s2blbl + 2 * cb * sb * s2blbr + pow(sb, 2) * s2brbr;
    double gs2b2b2 = pow(sb, 2) * s2blbl - 2 * cb * sb * s2blbr + pow(cb, 2) * s2brbr;

    double gs1t1t1 = pow(ct, 2) * s1tltl + 2 * ct * st * s1tltr + pow(st, 2) * s1trtr;
    double gs1t2t2 = pow(st, 2) * s1tltl - 2 * ct * st * s1tltr + pow(ct, 2) * s1trtr;
    double gs2t1t1 = pow(ct, 2) * s2tltl + 2 * ct * st * s2tltr + pow(st, 2) * s2trtr;
    double gs2t2t2 = pow(st, 2) * s2tltl - 2 * ct * st * s2tltr + pow(ct, 2) * s2trtr;

    double gs1tau11 = pow(cta, 2) * s1taull + 2 * cta * sta * s1taulr + pow(sta, 2) * s1taurr;
    double gs1tau22 = pow(sta, 2) * s1taull - 2 * cta * sta * s1taulr + pow(cta, 2) * s1taurr;
    double gs2tau11 = pow(cta, 2) * s2taull + 2 * cta * sta * s2taulr + pow(sta, 2) * s2taurr;
    double gs2tau22 = pow(sta, 2) * s2taull - 2 * cta * sta * s2taulr + pow(cta, 2) * s2taurr;

    //
    //	Ncf = color factor = 3 for (s)quarks and
    //							 = 1 for (s)leptons
    // Sum_f  = Sum over all the quarks and leptons
    // Sum_fd = Sum over all the down type quarks and leptons d, s, b, e, mu and tau
    // Sum_fu = Sum over all the down type quarks and leptons u, c, t, nu_e, nu_mu, nu_tau
    //----------------------------------------------------------------------------------------------------------------------------

    // Down fermion contributions:
    //
    // 1st part of the first line of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------

    double confd = -2 * ytau * rmtau / vd * su_a(rmtau) - 2 * 3 * yb * rmb / vd * su_a(rmb);

    // Up fermion contributions:
    //
    // 1st part of the first line of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    double confu = -2 * 3 * yt * rmt / vu * su_a(rmt);

    // Vd sfermion contributions:

    //
    // 2nd part of the first line of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    double dvdsf = 0.0;
    dvdsf += 3 * gs1t1t1 * su_a(mst1bp) + 3 * gs1t2t2 * su_a(mst2bp);
    dvdsf += 3 * gs1b1b1 * su_a(msb1) + 3 * gs1b2b2 * su_a(msb2);
    dvdsf += gs1tau11 * su_a(msta1bp) + gs1tau22 * su_a(msta2bp);
    dvdsf += 2 * (3 * gs1u1u1 * su_a(msu1) + 3 * gs1u2u2 * su_a(msu2) + 3 * gs1d1d1 * su_a(msd1) + 3 * gs1d2d2 * su_a(msd2) + gs1e1e1 * su_a(mse1) + gs1e2e2 * su_a(mse2));
    dvdsf += 2 * gs1n1n1 * su_a(msn1bp) + gs1n1n1 * su_a(msntau);
    dvdsf = 1.0 / sq2 / vd * dvdsf;

    // Vu sfermion contributions:

    //
    // 2nd part of the first line of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    double dvusf = 0.0;
    dvusf += 3 * gs2t1t1 * su_a(mst1bp) + 3 * gs2t2t2 * su_a(mst2bp);
    dvusf += +3 * gs2b1b1 * su_a(msb1) + 3 * gs2b2b2 * su_a(msb2);
    dvusf += gs2tau11 * su_a(msta1bp) + gs2tau22 * su_a(msta2bp);
    dvusf += 2 * (3 * gs2u1u1 * su_a(msu1) + 3 * gs2u2u2 * su_a(msu2) + 3 * gs2d1d1 * su_a(msd1) + 3 * gs2d2d2 * su_a(msd2) + gs2e1e1 * su_a(mse1) + gs2e2e2 * su_a(mse2));
    dvusf += 2 * gs2n1n1 * su_a(msn1bp) + gs2n1n1 * su_a(msntau);
    dvusf = 1.0 / sq2 / vu * dvusf;

    //
    // 2nd and 3rd line of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------

    // Vd higgs contributions:
    double dvdh = 0.0;
    dvdh += -pow(g, 2) * c2b / pow(cw, 2) / 8 * (su_a(ma) + 2 * su_a(mch)) + pow(g, 2) / 2 * su_a(mch);
    dvdh += +pow(g, 2) / pow(cw, 2) / 8 * (3 * pow(sal, 2) - pow(cal, 2) + s2a * tbeta) * su_a(ml);
    dvdh += +pow(g, 2) / pow(cw, 2) / 8 * (3 * pow(cal, 2) - pow(sal, 2) - s2a * tbeta) * su_a(mh);

    // Vd gauge contributions:

    //
    // Last line of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------

    double dvdwz = 3 * pow(g, 2) / 4 * (2 * su_a(mw) + su_a(mz) / pow(cw, 2)) + pow(g, 2) * c2b / pow(cw, 2) / 8 * (2 * su_a(mw) + su_a(mz));

    // Vd gaugino contributions:
    double dvdino = 0.0;
    double mn1 = dmn1;
    double mn2 = dmn2;
    double mn3 = dmn3;
    double mn4 = dmn4;
    double mc1 = dmc1;
    double mc2 = dmc2;


    //
    // Line number 4 of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------

    dvdino += +dxmn[1] * z[1][3] * (z[1][2] - z[1][1] * sw / cw) * su_a(mn1);
    dvdino += +dxmn[2] * z[2][3] * (z[2][2] - z[2][1] * sw / cw) * su_a(mn2);
    dvdino += +dxmn[3] * z[3][3] * (z[3][2] - z[3][1] * sw / cw) * su_a(mn3);
    dvdino += +dxmn[4] * z[4][3] * (z[4][2] - z[4][1] * sw / cw) * su_a(mn4);
    dvdino = -pow(g, 2) / mw / cbet * dvdino;

    //
    // Line number 5 of Eq. E4  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    dvdino += -sqrt(2.0) * pow(g, 2) / mw / cbet * (mc1 * v[1][1] * u[1][2] * su_a(mc1) + mc2 * v[2][1] * u[2][2] * su_a(mc2));

    //
    // Vu higgs contributions:
    
    //
    // 2nd and 3rd line of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    double dvuh = 0.0;
    dvuh += +pow(g, 2) * c2b / pow(cw, 2) / 8 * (su_a(ma) + 2 * su_a(mch)) + pow(g, 2) / 2 * su_a(mch);
    dvuh += +pow(g, 2) / pow(cw, 2) / 8 * (3 * pow(cal, 2) - pow(sal, 2) + s2a / tbeta) * su_a(ml);
    dvuh += +pow(g, 2) / pow(cw, 2) / 8 * (3 * pow(sal, 2) - pow(cal, 2) - s2a / tbeta) * su_a(mh);

    // Vu gauge contributions:

    //
    // Last line of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    double dvuwz = 3 * pow(g, 2) / 4 * (2 * su_a(mw) + su_a(mz) / pow(cw, 2));
    dvuwz += -pow(g, 2) * c2b / pow(cw, 2) / 8 * (2 * su_a(mw) + su_a(mz));

    // Vu neutralino contributions:

    //
    // Line number 4 of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------

    double dvuino = 0.0;
    dvuino += +dxmn[1] * z[1][4] * (z[1][2] - z[1][1] * sw / cw) * su_a(mn1);
    dvuino += +dxmn[2] * z[2][4] * (z[2][2] - z[2][1] * sw / cw) * su_a(mn2);
    dvuino += +dxmn[3] * z[3][4] * (z[3][2] - z[3][1] * sw / cw) * su_a(mn3);
    dvuino += +dxmn[4] * z[4][4] * (z[4][2] - z[4][1] * sw / cw) * su_a(mn4);
    dvuino = pow(g, 2) / mw / sbet * dvuino;

    //
    // Line number 5 of Eq. E5  (https://arxiv.org/pdf/hep-ph/9606211)
    // -----------------------------------------------------------------------------
    dvuino += -sqrt(2.0) * pow(g, 2) / mw / sbet * (mc1 * v[1][2] * u[1][1] * su_a(mc1) + mc2 * v[2][2] * u[2][1] * su_a(mc2));


    // 2-loop tadpole parts:
    double tad1st, tad2st, tad1sb, tad2sb, tad1w, tad2w, tad1bl, tad2bl, tad1l, tad2l;
    int imodel = ihflag;

    if (imodel >= 2)
    {
        // Two loop higgs part are not added in this code till now.. So we are doing the one loop corrections only..

        printf("\nThis program don't support two loop higgs contribution.\n So we are doing one loop corrections only.\n");
        tad1st = 0.0;
        tad2st = 0.0;
        tad1sb = 0.0;
        tad2sb = 0.0;
        tad1w = 0.0;
        tad2w = 0.0;
        tad1bl = 0.0;
        tad2bl = 0.0;
        tad1l = 0.0;
        tad2l = 0.0;
    }

    else
    {
        tad1st = 0.0;
        tad2st = 0.0;
        tad1sb = 0.0;
        tad2sb = 0.0;
        tad1w = 0.0;
        tad2w = 0.0;
        tad1bl = 0.0;
        tad2bl = 0.0;
        tad1l = 0.0;
        tad2l = 0.0;
    }

    //
    // Final contributions including 2-loop corrections:

    double tad1 = -cpi * (confd + dvdsf + dvdh + dvdwz + dvdino);
    double tad1loop = tad1st + tad1sb + tad1w + tad1l + tad1bl;
    *dvdvd2 = tad1 + tad1loop;

    double tad2 = -cpi * (confu + dvusf + dvuh + dvuwz + dvuino);
    double tad2loop = tad2st + tad2sb + tad2w + tad2l + tad2bl;
    *dvdvu2 = tad2 + tad2loop;

    //
    // Z boson self-energy at pow(q,2) = pow(mz,2)
    //	Eq(D1), Eq(D2), Eq(D3), Eq(D4), Eq(D5)
    // ------------------------------------------------------------------------------------------------------------------------------

    double qsz = pow(mzsave, 2);
    double mup = 1.0e-2;
    double mdo = 1.0e-2;
    double me = 0.5e-3;
    double mmu = 0.106;
    double ms = 0.1900;
    double mcq = 1.420;
    double mt = rmt;
    double mb = rmb;

    double eps = 1.0e-2;
    gmn[1] = fabs(dxmn[1]);
    gmn[2] = fabs(dxmn[2]);
    gmn[3] = fabs(dxmn[3]);
    gmn[4] = fabs(dxmn[4]);
    gmc[1] = mc1;
    gmc[2] = mc2;

    //
    // Contribution from standard model particles (3rd from last of Eq. D4). (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    double pizzf; // Warning : May be some mistakes here
    pizzf = 0.0;
    pizzf += 3 * (pow((.50 - 2 * sw2 / 3), 2) + pow((2 * sw2 / 3), 2)) * (creal(su_bh(qsz, mt, mt)) + creal(su_bh(qsz, mcq, mcq)) + creal(su_bh(qsz, mup, mup)));
    pizzf += 3 * (pow((-.50 + sw2 / 3), 2) + pow((-sw2 / 3), 2)) * (creal(su_bh(qsz, mb, mb)) + creal(su_bh(qsz, ms, ms)) + creal(su_bh(qsz, mdo, mdo)));
    pizzf += (pow((-.50 + sw2), 2) + pow((-sw2), 2)) * (creal(su_bh(qsz, me, me)) + creal(su_bh(qsz, mmu, mmu)) + creal(su_bh(qsz, mtau, mtau)));
    pizzf += pow(.50, 2) * 3 * creal(su_bh(qsz, eps, eps));
    pizzf += -12 * (.50 - 2 * sw2 / 3) * (2 * sw2 / 3) * (pow(mt, 2) * creal(su_b0(qsz, mt, mt)) + pow(mcq, 2) * creal(su_b0(qsz, mcq, mcq)) + pow(mup, 2) * creal(su_b0(qsz, mup, mup)));
    pizzf += -12 * (-.50 + sw2 / 3) * (-sw2 / 3) * (pow(mb, 2) * creal(su_b0(qsz, mb, mb)) + pow(ms, 2) * creal(su_b0(qsz, ms, ms)) + pow(mdo, 2) * creal(su_b0(qsz, mdo, mdo)));
    pizzf += -4 * (-.50 + sw2) * (-sw2) * (pow(me, 2) * creal(su_b0(qsz, me, me)) + pow(mmu, 2) * creal(su_b0(qsz, mmu, mmu)) + pow(mtau, 2) * creal(su_b0(qsz, mtau, mtau)));


    double pizzhs, pizzs, pizzb, pizzh0, pizzsu, pizzsl, pizzsd;

    //
    // Contribution from W and Z (3rd line and the first part of 4th line of Eq. D4). (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    pizzb = -2 * pow(cw, 4) * (2 * qsz + pow(mw, 2) - pow(mz, 2) * pow(sw, 4) / pow(cw, 2)) * creal(su_b0(qsz, mw, mw));
    pizzb += -(8 * pow(cw, 4) + pow((cw2 - sw2), 2)) * creal(su_bt22(qsz, mw, mw));

    //
    // This part is added and subtracted in SUSY. No idea why. 
    // ---------------------------------------------------------------------------------------------------------------------------    
    pizzh0 = -creal(su_bt22(qsz, mz, ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, ml));

    //
    // 1st, 2nd and second part of the 4th line of D4 (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    pizzhs = -pow(sin(beta - alfa), 2) * (creal(su_bt22(qsz, ma, mh)) + creal(su_bt22(qsz, mz, ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, ml)));
    pizzhs += -pow(cos(beta - alfa), 2) * (creal(su_bt22(qsz, mz, mh)) + creal(su_bt22(qsz, ma, ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, mh)));
    pizzhs += -pow((pow(cw, 2) - pow(sw, 2)), 2) * creal(su_bt22(qsz, mch, mch)) - pizzh0;

    //
    // 5th line of D4 (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    pizzsu = -12 * pow(((.50 - 2 * sw2 / 3) * pow(cos(thetbp), 2) - (2 * sw2 / 3) * pow(sin(thetbp), 2)), 2) * creal(su_bt22(qsz, mst1bp, mst1bp));
    pizzsu += -12 * pow((-(.50 - 2 * sw2 / 3) * pow(sin(thetbp), 2) + (2 * sw2 / 3) * pow(cos(thetbp), 2)), 2) * creal(su_bt22(qsz, mst2bp, mst2bp));
    pizzsu += -24 * pow(((.50) * sin(thetbp) * cos(thetbp)), 2) * creal(su_bt22(qsz, mst1bp, mst2bp));
    pizzsu += -24 * pow((.50 - 2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu1, msu1)) - 24 * pow((+2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu2, msu2));

    pizzsd = -12 * pow(((-.50 + sw2 / 3) * pow(cos(thebbp), 2) - (-sw2 / 3) * pow(sin(thebbp), 2)), 2) * creal(su_bt22(qsz, msb1, msb1));
    pizzsd += -12 * pow((-(-.50 + sw2 / 3) * pow(sin(thebbp), 2) + (-sw2 / 3) * pow(cos(thebbp), 2)), 2) * creal(su_bt22(qsz, msb2, msb2));
    pizzsd += -24 * pow(((-0.50) * sin(thebbp) * cos(thebbp)), 2) * creal(su_bt22(qsz, msb1, msb2));
    pizzsd += -24 * pow((-.50 + sw2 / 3), 2) * creal(su_bt22(qsz, msd1, msd1)) - 24 * pow((-sw2 / 3), 2) * creal(su_bt22(qsz, msd2, msd2));

    pizzsl = -4 * pow(((-.50 + sw2) * pow(cos(thelbp), 2) - (-sw2) * pow(sin(thelbp), 2)), 2) * creal(su_bt22(qsz, msta1bp, msta1bp));
    pizzsl += -4 * pow((-(-.50 + sw2) * pow(sin(thelbp), 2) + (-sw2) * pow(cos(thelbp), 2)), 2) * creal(su_bt22(qsz, msta2bp, msta2bp));
    pizzsl += -8 * pow((-.50 * sin(thelbp) * cos(thelbp)), 2) * creal(su_bt22(qsz, msta1bp, msta2bp));
    pizzsl += -8 * pow((-.50 + sw2), 2) * creal(su_bt22(qsz, mse1, mse1)) - 8 * pow(-sw2, 2) * creal(su_bt22(qsz, mse2, mse2));
    pizzsl += -8 * pow(.50, 2) * creal(su_bt22(qsz, msn1bp, msn1bp)) - 4 * pow(.50, 2) * creal(su_bt22(qsz, msntau, msntau));

    pizzs = pizzsl + pizzsd + pizzsu;

    //
    // 2nd last line of D4 (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    double pizzn = 0.0;
    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 4; j++)
            pizzn = pizzn + 1.0 / 4 * pow((z[i][3] * z[j][3] - z[i][4] * z[j][4]), 2) * (creal(su_bh(qsz, gmn[i], gmn[j])) - 2 * dxmn[i] * dxmn[j] * creal(su_b0(qsz, gmn[i], gmn[j])));

    //
    // Last line of D4 (https://arxiv.org/pdf/hep-ph/9606211)
    // ---------------------------------------------------------------------------------------------------------------------------

    double pizzc = 0.0;
    double pizzctemp = 0.0;
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 2; j++)
        {
            pizzctemp = 0.0;
            pizzctemp += (pow((2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]), 2) + pow((2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]), 2)) * creal(su_bh(qsz, gmc[i], gmc[j]));
            pizzctemp += +4 * (2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]) * (2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]) * gmc[i] * gmc[j] * creal(su_b0(qsz, gmc[i], gmc[j]));
            pizzc = pizzc + 1.0 / 4 * pizzctemp;
        }

    //
    // Sum of the susy contributions for pizz and final pizz(pow(mz,2))
    // ------------------------------------------------------------------------------------------------------------------------------
    double pizzsm = alph / 4.0 / pi / sw2 / cw2 * (pizzf + pizzb + pizzh0);
    double pizzsusy = alph / 4.0 / pi / sw2 / cw2 * (pizzhs + pizzs + pizzn + pizzc);
    pizz = pizzsm + pizzsusy;


    *pizz1 = pizz; // Wha have to pass this variable to the main program
    mz = mzsave;
    mw = mwsave;
    alfa = alfasave;

}
