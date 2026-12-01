#include <stdio.h>
#include <math.h>
#include "electroweak.h"
#include "variables.h"
#include "loop_integrals.h"

// ============================================================================================================
// Self energy of W and Z particles
// ============================================================================================================

//
// Precision corrections in the minimal supersymmetric standard model
//		By D.M. Pierce, Jonathan A. Bagger, K.T. Matchev and Ren-jie Zhang
//		arXiv:0709.1075v1  [hep-ph]       ....   (All the equations are given in the appendix of this paper)
// ------------------------------------------------------------------------------------------------------------

//
// Calculates essentially the pizz(q),piww(q) at q=mz and q=0 for calculating s^2_w, g1, g2 (mz) in Drbar scheme
// Where pizz, and piww are self energies of the Z and W bosons
// ------------------------------------------------------------------------------------------------------------

void su_pixx(double sw2, double g, double g1, double tbeta, double *pizz, double *piww, double *piww0, double rmtop)
{
    // MZ sfermion state; masses and angles use the same convention.
    const double mse1 = mse1sfbp;
    const double mse2 = mse2sfbp;
    const double msn1 = msn1sfbp;
    const double msntau = msntausfbp;
    const double msta1 = msta1sfbp;
    const double msta2 = msta2sfbp;
    const double msb1 = msb1sfbp;
    const double msb2 = msb2sfbp;
    const double mst1 = mst1sfbp;
    const double mst2 = mst2sfbp;
    const double thet = thetsfbp;
    const double theb = thebsfbp;
    const double thel = thelsfbp;

    // Fortran /SU_higgsrunz/: running values, separate from spectrum outputs.
    const double running_ml = mlrunz;
    const double running_mh = mhrunz;
    const double running_ma = marunz;
    const double running_mch = mchrunz;
    const double running_alfa = alpharunz;


    // May be something wrong in the variable passing.. Things are not matching

    double mb = mbpole;
    double mt = mtpole;

    double sq2, cw2, sw, cw;
    double mup, mdo, me, mmu;
    double mcq, eps, ms;
    double sal, cal, mtsave;

    double mc1 = dmc1, mc2 = dmc2;

    //
    // basic parameters and definitions used:
    //----------------------------------------------------------------------------------------------------------------------------

    sq2 = sqrt(2.0);
    cw2 = 1.0 - sw2;
    sw = sqrt(sw2);
    cw = sqrt(cw2);

    //
    // defining other parameters for the higgs mass calculation
    //----------------------------------------------------------------------------------------------------------------------------
    const double beta = atan(tbeta);
    mup = 1.e-2;
    mdo = 1.e-2;
    me = 0.5e-3;
    mmu = 0.106;
    ms = 0.190;
    mcq = 1.42;
    eps = 1.0e-2;

    gmn[1] = fabs(dxmn[1]); // Probabily the Nutralino and the Chargino Masses
    gmn[2] = fabs(dxmn[2]);
    gmn[3] = fabs(dxmn[3]);
    gmn[4] = fabs(dxmn[4]);
    gmc[1] = mc1;
    gmc[2] = mc2;



    sal = sin(running_alfa);
    cal = cos(running_alfa);

    mtsave = mt;

    if (rmtop != 0.0)
        mt = rmtop;

    //
    // Z boson self-energy at pow(q,2)=pow(mz,2)
    //----------------------------------------------------------------------------------------------------------------------------

    double qsz, pizzf, pizzb, pizzh0, pizzhs, pizzsu, pizzsd;
    double pizzsl, pizzc, pizzn, pizzsusy, pizzs, pizzf0;
    double pizzsm, pizzb0, pizzh00, pizzhs0, pizzsu0;

    qsz = pow(mz, 2);

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Contribution from standard model particles (3rd from last of Eq. D4).
    // -------------------------------------------------------------------------

    pizzf = 3 * (pow((.50 - 2 * sw2 / 3), 2) + pow((2 * sw2 / 3), 2)) * (creal(su_bh(qsz, mt, mt)) + creal(su_bh(qsz, mcq, mcq)) + creal(su_bh(qsz, mup, mup)));
    pizzf += +3 * (pow((-.50 + sw2 / 3), 2) + pow((-sw2 / 3), 2)) * (creal(su_bh(qsz, mb, mb)) + creal(su_bh(qsz, ms, ms)) + creal(su_bh(qsz, mdo, mdo)));
    pizzf += +(pow((-.50 + sw2), 2) + pow((-sw2), 2)) * (creal(su_bh(qsz, me, me)) + creal(su_bh(qsz, mmu, mmu)) + creal(su_bh(qsz, mtau, mtau)));
    pizzf += +pow(.50, 2) * 3 * creal(su_bh(qsz, eps, eps));
    pizzf += -12 * (.50 - 2 * sw2 / 3) * (2 * sw2 / 3) * (pow(mt, 2) * creal(su_b0(qsz, mt, mt)) + pow(mcq, 2) * creal(su_b0(qsz, mcq, mcq)) + pow(mup, 2) * creal(su_b0(qsz, mup, mup)));
    pizzf += -12 * (-.50 + sw2 / 3) * (-sw2 / 3) * (pow(mb, 2) * creal(su_b0(qsz, mb, mb)) + pow(ms, 2) * creal(su_b0(qsz, ms, ms)) + pow(mdo, 2) * creal(su_b0(qsz, mdo, mdo)));
    pizzf += -4 * (-.50 + sw2) * (-sw2) * (pow(me, 2) * creal(su_b0(qsz, me, me)) + pow(mmu, 2) * creal(su_b0(qsz, mmu, mmu)) + pow(mtau, 2) * creal(su_b0(qsz, mtau, mtau)));


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Contribution from W and Z (3rd line and the first part of 4th line of Eq. D4).
    // -------------------------------------------------------------------------    
    pizzb = -2 * pow(cw, 4) * (2 * qsz + pow(mw, 2) - pow(mz, 2) * pow(sw, 4) / pow(cw, 2)) * creal(su_b0(qsz, mw, mw)) - (8 * pow(cw, 4) + pow((cw2 - sw2), 2)) * creal(su_bt22(qsz, mw, mw));

    //
    // This line is added and substracted later in SUSPECT code. I am not completely sure about this line. 
    // So I am keeping it. But I don't understand it properly.  
    // -----------------------------------------------------------------------------------------------------
    pizzh0 = -creal(su_bt22(qsz, mz, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_ml));   

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Contribution from sfermions (1st, 2nd and the second part of 4th line of Eq. D4).
    // -------------------------------------------------------------------------

    pizzhs = -pow(sin(beta - running_alfa), 2) * (creal(su_bt22(qsz, running_ma, running_mh)) + creal(su_bt22(qsz, mz, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_ml)));
    pizzhs += -pow(cos(beta - running_alfa), 2) * (creal(su_bt22(qsz, mz, running_mh)) + creal(su_bt22(qsz, running_ma, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_mh)));
    pizzhs += -pow((pow(cw, 2) - pow(sw, 2)), 2) * creal(su_bt22(qsz, running_mch, running_mch)) - pizzh0;

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  gf = If3 - ef sw^2        (Check A7 and A8)
    //  Contribution from sfermions (5th line of Eq. D4).
    // -------------------------------------------------------------------------

    pizzsu = -12 * pow(((.50 - 2 * sw2 / 3) * pow(cos(thet), 2) - (2 * sw2 / 3) * pow(sin(thet), 2)), 2) * creal(su_bt22(qsz, mst1, mst1));
    pizzsu += -12 * pow((-(.50 - 2 * sw2 / 3) * pow(sin(thet), 2) + (2 * sw2 / 3) * pow(cos(thet), 2)), 2) * creal(su_bt22(qsz, mst2, mst2));
    pizzsu += -24 * pow(((.50) * sin(thet) * cos(thet)), 2) * creal(su_bt22(qsz, mst1, mst2));
    pizzsu += -24 * pow((.50 - 2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu1sfbp, msu1sfbp)) - 24 * pow((+2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu2sfbp, msu2sfbp));

    pizzsd = -12 * pow(((-.50 + sw2 / 3) * pow(cos(theb), 2) - (-sw2 / 3) * pow(sin(theb), 2)), 2) * creal(su_bt22(qsz, msb1, msb1));
    pizzsd += -12 * pow((-(-.50 + sw2 / 3) * pow(sin(theb), 2) + (-sw2 / 3) * pow(cos(theb), 2)), 2) * creal(su_bt22(qsz, msb2, msb2));
    pizzsd += -24 * pow(((-0.50) * sin(theb) * cos(theb)), 2) * creal(su_bt22(qsz, msb1, msb2));
    pizzsd += -24 * pow((-.50 + sw2 / 3), 2) * creal(su_bt22(qsz, msd1sfbp, msd1sfbp)) - 24 * pow((-sw2 / 3), 2) * creal(su_bt22(qsz, msd2sfbp, msd2sfbp));

    pizzsl = -4 * pow(((-.50 + sw2) * pow(cos(thel), 2) - (-sw2) * pow(sin(thel), 2)), 2) * creal(su_bt22(qsz, msta1, msta1));
    pizzsl += -4 * pow((-(-.50 + sw2) * pow(sin(thel), 2) + (-sw2) * pow(cos(thel), 2)), 2) * creal(su_bt22(qsz, msta2, msta2));
    pizzsl += -8 * pow(((-.50) * sin(thel) * cos(thel)), 2) * creal(su_bt22(qsz, msta1, msta2));
    pizzsl += -8 * pow((-.50 + sw2), 2) * creal(su_bt22(qsz, mse1, mse1));
    pizzsl += -8 * pow((-sw2), 2) * creal(su_bt22(qsz, mse2, mse2));

    pizzsl += -8 * pow((.50), 2) * creal(su_bt22(qsz, msn1, msn1)) - 4 * pow((.50), 2) * creal(su_bt22(qsz, msntau, msntau));

    double mampizzs;
    mampizzs = pizzsl + pizzsd + pizzsu;

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Neutralinos (2nd last line of Eq. D4).             
    // -------------------------------------------------------------------------
    
    pizzn = 0.0;

    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 4; j++)
            pizzn = pizzn + 1.0 / 4 * pow((z[i][3] * z[j][3] - z[i][4] * z[j][4]), 2) * (creal(su_bh(qsz, gmn[i], gmn[j])) - 2 * dxmn[i] * dxmn[j] * creal(su_b0(qsz, gmn[i], gmn[j])));

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Charginos (last line of Eq. D4).             
    // -------------------------------------------------------------------------

    pizzc = 0.0;
    double temp;

    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 2; j++)
        {
            temp = 0.0;
            temp += (pow((2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]), 2) + pow((2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]), 2)) * creal(su_bh(qsz, gmc[i], gmc[j]));
            temp += +4 * (2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]) * (2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]) * gmc[i] * gmc[j] * creal(su_b0(qsz, gmc[i], gmc[j]));
            pizzc = pizzc + 1.0 / 4 * temp;
        }

    //
    // Sum of the susy contributions for pizz and final pizz(pow(mz,2))
    //----------------------------------------------------------------------------------------------------------------------------

    double alph = alpha;
    pizzsm = alph / 4 / pi / sw2 / cw2 * (pizzf + pizzb + pizzh0);
    pizzsusy = alph / 4 / pi / sw2 / cw2 * (pizzhs + mampizzs + pizzn + pizzc);
    *pizz = pizzsm + pizzsusy;


    /*

    //
    // Z boson self-energy at pow(q,2)=0
    //----------------------------------------------------------------------------------------------------------------------------

    qsz = eps;

    pizzf0 = 3 * (pow((.50 - 2 * sw2 / 3), 2) + pow((2 * sw2 / 3), 2)) * (creal(su_bh(qsz, mt, mt)) + creal(su_bh(qsz, mcq, mcq)) + creal(su_bh(qsz, mup, mup)));
    pizzf0 += 3 * (pow((-.50 + sw2 / 3), 2) + pow((-sw2 / 3), 2)) * (creal(su_bh(qsz, mb, mb)) + creal(su_bh(qsz, ms, ms)) + creal(su_bh(qsz, mdo, mdo)));
    pizzf0 += +(pow((-.50 + sw2), 2) + pow((-sw2), 2)) * (creal(su_bh(qsz, me, me)) + creal(su_bh(qsz, mmu, mmu)) + creal(su_bh(qsz, mtau, mtau)));
    pizzf0 += +pow(.50, 2) * 3 * creal(su_bh(qsz, eps, eps)) - 12 * (.50 - 2 * sw2 / 3) * (2 * sw2 / 3) * (pow(mt, 2) * creal(su_b0(qsz, mt, mt)) + pow(mcq, 2) * creal(su_b0(qsz, mcq, mcq)) + pow(mup, 2) * creal(su_b0(qsz, mup, mup)));
    pizzf0 += -12 * (-.50 + sw2 / 3) * (-sw2 / 3) * (pow(mb, 2) * creal(su_b0(qsz, mb, mb)) + pow(ms, 2) * creal(su_b0(qsz, ms, ms)) + pow(mdo, 2) * creal(su_b0(qsz, mdo, mdo)));
    pizzf0 += -4 * (-.50 + sw2) * (-sw2) * (pow(me, 2) * creal(su_b0(qsz, me, me)) + pow(mmu, 2) * creal(su_b0(qsz, mmu, mmu)) + pow(mtau, 2) * creal(su_b0(qsz, mtau, mtau)));

    pizzb0 = -2 * pow(cw, 4) * (2 * qsz + pow(mw, 2) - pow(mz, 2) * pow(sw, 4) / pow(cw, 2)) * creal(su_b0(qsz, mw, mw)) - (8 * pow(cw, 4) + pow((cw2 - sw2), 2)) * creal(su_bt22(qsz, mw, mw));

    pizzh00 = -creal(su_bt22(qsz, mz, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_ml));

    pizzhs0 = -pow(sin(beta - running_alfa), 2) * (creal(su_bt22(qsz, running_ma, running_mh)) + creal(su_bt22(qsz, mz, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_ml)));
    pizzhs0 += -pow(cos(beta - running_alfa), 2) * (creal(su_bt22(qsz, mz, running_mh)) + creal(su_bt22(qsz, running_ma, running_ml)) - pow(mz, 2) * creal(su_b0(qsz, mz, running_mh)));
    pizzhs0 += -pow((pow(cw, 2) - pow(sw, 2)), 2) * creal(su_bt22(qsz, running_mch, running_mch)) - pizzh00;

    pizzsu0 = -12 * pow(((.50 - 2 * sw2 / 3) * pow(cos(thet), 2) - (2 * sw2 / 3) * pow(sin(thet), 2)), 2) * creal(su_bt22(qsz, mst1, mst1));
    pizzsu0 += -12 * pow((-(.50 - 2 * sw2 / 3) * pow(sin(thet), 2) + (2 * sw2 / 3) * pow(cos(thet), 2)), 2) * creal(su_bt22(qsz, mst2, mst2));
    pizzsu0 += -24 * pow(((.50) * sin(thet) * cos(thet)), 2) * creal(su_bt22(qsz, mst1, mst2));
    pizzsu0 += -24 * pow((.50 - 2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu1sfbp, msu1sfbp)) - 24 * pow((+2 * sw2 / 3), 2) * creal(su_bt22(qsz, msu2sfbp, msu2sfbp));

    double pizzsd0 = -12 * pow(((-.50 + sw2 / 3) * pow(cos(theb), 2) - (-sw2 / 3) * pow(sin(theb), 2)), 2) * creal(su_bt22(qsz, msb1, msb1));
    pizzsd0 += -12 * pow((-(-.50 + sw2 / 3) * pow(sin(theb), 2) + (-sw2 / 3) * pow(cos(theb), 2)), 2) * creal(su_bt22(qsz, msb2, msb2));
    pizzsd0 += -24 * pow(((-0.50) * sin(theb) * cos(theb)), 2) * creal(su_bt22(qsz, msb1, msb2));
    pizzsd0 += -24 * pow((-.50 + sw2 / 3), 2) * creal(su_bt22(qsz, msd1sfbp, msd1sfbp)) - 24 * pow((-sw2 / 3), 2) * creal(su_bt22(qsz, msd2sfbp, msd2sfbp));

    double pizzsl0 = -4 * pow(((-.50 + sw2) * pow(cos(thel), 2) - (-sw2) * pow(sin(thel), 2)), 2) * creal(su_bt22(qsz, msta1, msta1));
    pizzsl0 += -4 * pow((-(-.50 + sw2) * pow(sin(thel), 2) + (-sw2) * pow(cos(thel), 2)), 2) * creal(su_bt22(qsz, msta2, msta2));
    pizzsl0 += -8 * pow(((-.50) * sin(thel) * cos(thel)), 2) * creal(su_bt22(qsz, msta1, msta2)) - 8 * pow((-.50 + sw2), 2) * creal(su_bt22(qsz, mse1, mse1));
    pizzsl0 += -8 * pow((-sw2), 2) * creal(su_bt22(qsz, mse2, mse2));

    // correction msn1-> msntau (jlk)
    pizzsl0 += -8 * pow((.50), 2) * creal(su_bt22(qsz, msn1, msn1)) - 4 * pow((.50), 2) * creal(su_bt22(qsz, msntau, msntau));

    // Chek what this line is doing here
    double pizzs0 = pizzsl0 + pizzsd0 + pizzsu0;

    double pizzn0 = 0.0;

    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 4; j++)
            pizzn0 = pizzn0 + 1.0 / 4 * pow((z[i][3] * z[j][3] - z[i][4] * z[j][4]), 2) * (creal(su_bh(qsz, gmn[i], gmn[j])) - 2 * dxmn[i] * dxmn[j] * creal(su_b0(qsz, gmn[i], gmn[j])));

    double pizzc0 = 0.0;

    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 2; j++)
        {
            temp = (pow((2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]), 2) + pow((2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]), 2)) * creal(su_bh(qsz, gmc[i], gmc[j]));
            temp += +4 * (2 * cw2 * v[i][1] * v[j][1] + (cw2 - sw2) * v[i][2] * v[j][2]) * (2 * cw2 * u[i][1] * u[j][1] + (cw2 - sw2) * u[i][2] * u[j][2]) * gmc[i] * gmc[j] * creal(su_b0(qsz, gmc[i], gmc[j]));
            pizzc0 = pizzc0 + 1.0 / 4 * temp;
        }

    //
    // Sum of the susy contributions for pizz and final pizz(pow(mz,2))
    //----------------------------------------------------------------------------------------------------------------------------

    double pizzsm0 = alph / 4 / pi / sw2 / cw2 * (pizzf0 + pizzb0 + pizzh00);
    double pizzsusy0 = alph / 4 / pi / sw2 / cw2 * (pizzhs0 + pizzs0 + pizzn0 + pizzc0); // Check something is wrong
    double pizz0 = pizzsm0 + pizzsusy0;

    */    


    //
    // W boson self-energy at pow(q,2)=pow(mw,2)
    //----------------------------------------------------------------------------------------------------------------------------

    double qsw = pow(mw, 2); // Check something wrong here..

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from SM particles (2nd last line first part of Eq D9).             
    // -------------------------------------------------------------------------

    temp = 3.0 / 2 * (creal(su_bh(qsw, mt, mb)) + creal(su_bh(qsw, mcq, ms)));
    temp += 3.0 / 2 * (creal(su_bh(qsw, mup, mdo)));
    temp += 0.50 * (creal(su_bh(qsw, me, eps)) + creal(su_bh(qsw, mmu, eps)));
    temp += 0.50 * creal(su_bh(qsw, mtau, eps));
    double piwwf = temp;

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from W and Z (2nd part of 3rd line and 4th aand 5th line of Eq D9).             
    // -------------------------------------------------------------------------
    double piwwb = -(1.0 + 8 * pow(cw, 2)) * creal(su_bt22(qsw, mz, mw));
    piwwb += -pow(sw, 2) * (8 * creal(su_bt22(qsw, mw, eps)) + 4 * qsw * creal(su_b0(qsw, mw, eps)));
    piwwb += -((4 * qsw + pow(mz, 2) + pow(mw, 2)) * pow(cw, 2) - pow(mz, 2) * pow(sw, 4)) * creal(su_b0(qsw, mz, mw));


    // This line is added in substracted later in SUSPECT code. I am not completely sure about this line. 
    // So I am keeping it. But I don't understand it properly.  
    // -----------------------------------------------------------------------------------------------------
    double piwwh0 = -creal(su_bt22(qsw, running_ml, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_ml, mw));


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Hhiggs etc (1st and 2nd line and first part of 3rd line of Eq. D9).             
    // -------------------------------------------------------------------------

    double piwwhs = -pow(sin(beta - running_alfa), 2) * (creal(su_bt22(qsw, running_mh, running_mch)) + creal(su_bt22(qsw, running_ml, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_ml, mw)));
    piwwhs += -pow(cos(beta - running_alfa), 2) * (creal(su_bt22(qsw, running_ml, running_mch)) + creal(su_bt22(qsw, running_mh, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_mh, mw)));
    piwwhs += -creal(su_bt22(qsw, running_ma, running_mch)) - piwwh0;


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from SUSY particle (2nd last line of Eq. D9).             
    // -------------------------------------------------------------------------

    temp = 2 * creal(su_bt22(qsw, msu1sfbp, msd1sfbp)) + pow(cos(thet), 2) * pow(cos(theb), 2) * creal(su_bt22(qsw, mst1, msb1));
    temp += +pow(cos(thet), 2) * pow(sin(theb), 2) * creal(su_bt22(qsw, mst1, msb2)) + pow(sin(thet), 2) * pow(cos(theb), 2) * creal(su_bt22(qsw, mst2, msb1));
    temp += +pow(sin(thet), 2) * pow(sin(theb), 2) * creal(su_bt22(qsw, mst2, msb2));
    double piwws = -2 * 3 * temp;
    piwws = piwws - 2 * (2 * creal(su_bt22(qsw, msn1, mse1)) + pow(cos(thel), 2) * creal(su_bt22(qsw, msntau, msta1)) + pow(sin(thel), 2) * creal(su_bt22(qsw, msntau, msta2)));

    
    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Charginos and Neutralinos (last line of Eq. D9).             
    // -------------------------------------------------------------------------

    double piwwnc = 0.0;
    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 2; j++)
        {
            piwwnc = piwwnc + (pow((-z[i][2] * v[j][1] + z[i][4] * v[j][2] / sq2), 2) + pow((-z[i][2] * u[j][1] - z[i][3] * u[j][2] / sq2), 2)) * creal(su_bh(qsw, gmn[i], gmc[j]));
            piwwnc = piwwnc + 4 * (-z[i][2] * v[j][1] + z[i][4] * v[j][2] / sq2) * (-z[i][2] * u[j][1] - z[i][3] * u[j][2] / sq2) * dxmn[i] * gmc[j] * creal(su_b0(qsw, gmn[i], gmc[j]));
        }

    //
    // Sum of the susy contributions for piww and final piww(pow(mw,2))
    //----------------------------------------------------------------------------------------------------------------------------

    double piwwsm = alph / 4 / pi / sw2 * (piwwf + piwwb + piwwh0);
    double piwwsusy = alph / 4 / pi / sw2 * (piwwhs + piwws + piwwnc);
    *piww = piwwsm + piwwsusy;

    //
    // W boson self-energy at pow(q,2)=0
    //----------------------------------------------------------------------------------------------------------------------------

    qsw = eps;

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from SM particles (2nd last line first part of Eq D9).             
    // -------------------------------------------------------------------------

    double piwwf0 = 3.0 / 2 * (creal(su_bh(qsw, mt, mb)) + creal(su_bh(qsw, mcq, ms)) + creal(su_bh(qsw, mup, mdo)));
    piwwf0 += +0.50 * (creal(su_bh(qsw, me, eps)) + creal(su_bh(qsw, mmu, eps)) + creal(su_bh(qsw, mtau, eps)));


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from W and Z (2nd part of 3rd line and 4th aand 5th line of Eq D9).             
    // -------------------------------------------------------------------------    

    double piwwb0 = -(1.0 + 8 * pow(cw, 2)) * creal(su_bt22(qsw, mz, mw)) - pow(sw, 2) * (8 * creal(su_bt22(qsw, mw, eps)) + 4 * qsw * creal(su_b0(qsw, mw, eps)));
    piwwb0 += -((4 * qsw + pow(mz, 2) + pow(mw, 2)) * pow(cw, 2) - pow(mz, 2) * pow(sw, 4)) * creal(su_b0(qsw, mz, mw));


    // This line is added in substracted later in SUSPECT code. I am not completely sure about this line. 
    // So I am keeping it. But I don't understand it properly.  
    // -----------------------------------------------------------------------------------------------------

    double piwwh00 = -creal(su_bt22(qsw, running_ml, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_ml, mw));

    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Hhiggs etc (1st and 2nd line and first part of 3rd line of Eq. D9).             
    // -------------------------------------------------------------------------

    double piwwhs0 = -pow(sin(beta - running_alfa), 2) * (creal(su_bt22(qsw, running_mh, running_mch)) + creal(su_bt22(qsw, running_ml, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_ml, mw)));
    piwwhs0 += -pow(cos(beta - running_alfa), 2) * (creal(su_bt22(qsw, running_ml, running_mch)) + creal(su_bt22(qsw, running_mh, mw)) - pow(mw, 2) * creal(su_b0(qsw, running_mh, mw)));
    piwwhs0 += -creal(su_bt22(qsw, running_ma, running_mch)) - piwwh00;


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from SUSY particle (2nd last line of Eq. D9).             
    // -------------------------------------------------------------------------

    double piwws0 = 2 * creal(su_bt22(qsw, msu1sfbp, msd1sfbp));
    piwws0 += +pow(cos(thet), 2) * pow(cos(theb), 2) * creal(su_bt22(qsw, mst1, msb1));
    piwws0 += +pow(cos(thet), 2) * pow(sin(theb), 2) * creal(su_bt22(qsw, mst1, msb2));
    piwws0 += +pow(sin(thet), 2) * pow(cos(theb), 2) * creal(su_bt22(qsw, mst2, msb1));
    piwws0 += +pow(sin(thet), 2) * pow(sin(theb), 2) * creal(su_bt22(qsw, mst2, msb2));
    piwws0 = -2 * 3 * piwws0;
    piwws0 += -2 * (2 * creal(su_bt22(qsw, msn1, mse1)) + pow(cos(thel), 2) * creal(su_bt22(qsw, msntau, msta1)) + pow(sin(thel), 2) * creal(su_bt22(qsw, msntau, msta2)));


    //            
    //  PRECISION CORRECTIONS IN THE MINIMAL SUPERSYMMETRIC STANDARD MODEL
    //  Correction from Charginos and Neutralinos (last line of Eq. D9).             
    // -------------------------------------------------------------------------

    double piwwnc0 = 0.0;
    for (int i = 1; i <= 4; i++)
        for (int j = 1; j <= 2; j++)
        {
            piwwnc0 = piwwnc0 + (pow((-z[i][2] * v[j][1] + z[i][4] * v[j][2] / sq2), 2) + pow((-z[i][2] * u[j][1] - z[i][3] * u[j][2] / sq2), 2)) * creal(su_bh(qsw, gmn[i], gmc[j]));
            piwwnc0 = piwwnc0 + +4 * (-z[i][2] * v[j][1] + z[i][4] * v[j][2] / sq2) * (-z[i][2] * u[j][1] - z[i][3] * u[j][2] / sq2) * dxmn[i] * gmc[j] * creal(su_b0(qsw, gmn[i], gmc[j]));
        }

    //
    // Sum of the susy contributions for piww and final piww(0)
    //----------------------------------------------------------------------------------------------------------------------------

    double piwwsm0 = alph / 4 / pi / sw2 * (piwwf0 + piwwb0 + piwwh00);
    double piwwsusy0 = alph / 4 / pi / sw2 * (piwwhs0 + piwws0 + piwwnc0);
    *piww0 = piwwsm0 + piwwsusy0;

    mt = mtsave;
}



double su_frho(double x, double y)
{
    if (x == y)
        return (0.0);
    else
        return (x + y - 2 * x * y / (x - y) * log(x / y));
}


//
// Define first the functions to be used in the calculation. These functions are used by su_runningcp()
// Ref : Eq(C7)
// ------------------------------------------------------------------------------------------------------------------------------------------

double su_frhol(double r)
{
    double frhol1;
    frhol1 = 19.0 - 33.0 / 2 * r + 43.0 / 12 * pow(r, 2) + 7.0 / 120 * pow(r, 3) - pi * sqrt(r) * (4.0 - 3.0 / 2 * r + 3.0 / 32 * pow(r, 2) + pow(r, 3) / 256);
    frhol1 += -pow(pi, 2) * (2.0 - 2 * r + pow(r, 2) / 2) - log(r) * (3 * r - pow(r, 2) / 2);
    return (frhol1);
}


//
// Define first the functions to be used in the calculation. These functions are used by su_runningcp()
// Ref : Eq(C8)
// ------------------------------------------------------------------------------------------------------------------------------------------

double su_frhoh(double r)
{
    double frhoh1;
    frhoh1 = pow(log(r), 2) * (3.0 / 2 - 9.0 / r - 15.e0 / pow(r, 2) - 48.0 / pow(r, 3) - 168.0 / pow(r, 4) - 612.0 / pow(r, 5));
    frhoh1 += -log(r) * (27.0 / 2 + 4.0 / r - 125.0 / 4 / pow(r, 2) - 558.0 / 5 / pow(r, 3) - 8307.0 / 20 / pow(r, 4) - 109321.0 / 70 / pow(r, 5));
    frhoh1 += +pow(pi, 2) * (1.0 - 4.0 / r - 5.0 / pow(r, 2) - 16.0 / pow(r, 3) - 56.0 / pow(r, 4) - 204.0 / pow(r, 5));
    frhoh1 += +49.0 / 4 + 2.0 / 3 / r + 1613.0 / 48 / pow(r, 2) + 87.570 / pow(r, 3) + 341959.0 / 1200 / pow(r, 4) + 9737663.0 / 9800 / pow(r, 5);
    return (frhoh1);
}


//
// Here come the subroutines for the radiative corrections to electroweak parameters (s^2_w etc) in drbar scheme:
// This routine is for the running gauge couplings and sin^2theta_w a la bpmz
// -----------------------------------------------------------------------------------------------------------------------------------------------------------

void su_runningcp(double alphas, double mt, double rmt, double rmg, double tbeta, double pizz, double piww, double piww0, double *alphadr, double *alphasdr, double *sw2dr)
{
    // MZ sfermion state; masses and angles use the same convention.
    const double mse1 = mse1sfbp;
    const double mse2 = mse2sfbp;
    const double msta1 = msta1sfbp;
    const double msta2 = msta2sfbp;
    const double msb1 = msb1sfbp;
    const double msb2 = msb2sfbp;
    const double mst1 = mst1sfbp;
    const double mst2 = mst2sfbp;
    const double thet = thetsfbp;
    const double theb = thebsfbp;

    // Fortran /SU_higgsrunz/: running values, separate from spectrum outputs.
    const double running_ml = mlrunz;
    const double running_mh = mhrunz;
    const double running_ma = marunz;
    const double running_mch = mchrunz;
    const double running_alfa = alpharunz;

    //
    // First thing to calculate: the running of alpha, including only the contributions of susy particles and the one of the top quark.
    // The commons are as those of the hloop routine.
    // Note that alphamz and alphasmz are the input values read by suspect  i.e. alpha(mz) and alphas(mz) in the msbar scheme.
    // ------------------------------------------------------------------------------------------------------------------------------------------

    double mc1 = dmc1;
    double mc2 = dmc2;
    double alph = alpha;

    double beta = atan(tbeta);

    double ct = cos(thet);
    double st = sin(thet);
    double cb = cos(theb);
    double sb = sin(theb);

    //
    // The DR electromagnetic coupling, Eq(C1)
    // ---------------------------------------------------------------------------------------------------------------

    double temp = 0.0;
    // temp += -7*log(mw/mz);											// I think this part is missing in the SUSPECT code.  But check it properly
    temp += +16.0 / 9 * log(mt / mz) + log(running_mch / mz) / 3 + 4.0 / 9 * (2 * log(msu1sfbp / mz) + 2 * log(msu2sfbp / mz) + log(mst1 / mz) + log(mst2 / mz));
    temp += +1.0 / 9 * (2 * log(msd1sfbp / mz) + 2 * log(msd2sfbp / mz) + log(msb1 / mz) + log(msb2 / mz));
    temp += +1.0 / 3 * (2 * log(mse1 / mz) + 2 * log(mse2 / mz) + log(msta1 / mz) + log(msta2 / mz)) + 4.0 / 3 * (log(mc1 / mz) + log(mc2 / mz));
    double dalpha = - alph / (2 * pi) * temp;  //+ 0.0682                 // I think 0.682 is missing SUSPECT code.
    *alphadr = alph / (1.0 - dalpha); // I think this part is missing in the SUSYSOFT code.  But check it properly

    //
    // The DR electromagnetic coupling, Eq(2), Eq(3)
    // Related to g_3 couplings g_3^2(Mz)/ (4\pi) = \alpha_s(Mz) / (1 - \Delta \alpha_s)  
    // ---------------------------------------------------------------------------------------------------------------

    double dalphas;
    dalphas = 1.0 / 2 - 2.0 / 3 * log(rmt / mz) - 2 * log(fabs(rmg) / mz);
    dalphas += -1.0 / 6 * (2 * log(msu1sfbp / mz) + 2 * log(msu2sfbp / mz) + log(mst1 / mz) + log(mst2 / mz) + 2 * log(msd1sfbp / mz) + 2 * log(msd2sfbp / mz) + log(msb1 / mz) + log(msb2 / mz));
    dalphas = alphas / (2 * pi) * dalphas;
    *alphasdr = alphas / (1.0 - dalphas);

    //
    // Now we calculate sin^2theta_w in the DR-scheme. In fact it turns out that we don't need input value measured at lep
    // or for the w mass in principle. However, to define the tree level quantities we need the value of m_w.
    // ---------------------------------------------------------------------------------------------------------------

    double cw2 = 1.0 - sw2;

    //
    // We first start with the calculation of the rho parameter at two-loop
    // Two--loop qcd corrections to the t/b contributions.
    // Eq(C6)
    // ---------------------------------------------------------------------------------------------------------------

    double drho2f = *alphadr / 4 / pi / sw2 * alphas / pi * (-2.145 * pow(mt, 2) / pow(mw, 2) + 1.262 * log(mt / mz) - 2.240 - 0.85 * pow(mz, 2) / pow(mt, 2));

    //
    //	Two loop higgs contribution:
    // Eq(C9), Eq(C10)
    // ---------------------------------------------------------------------------------------------------------------

    double drhol = su_frhol(running_ml / mt);
    double drhoh, drhoa;

    if (running_ma / mt <= 1.90)
    {
        drhoh = su_frhol(running_mh / mt);
        drhoa = su_frhol(running_mh / mt);
    }
    else
    {
        drhoh = su_frhoh(running_mh / mt);
        drhoa = su_frhoh(running_mh / mt);
    }

    //
    // The corresponding G^2 m_t^4 higher-order contributions from the heavy Higgs bosons
    // However these contributions are negligable
    // Eq. C10 
    //----------------------------------------------------------------------------------------------------

    temp = 0.0;
    temp += pow(cos(running_alfa), 2) / pow(sin(beta), 2) * drhol;
    temp += +pow(sin(running_alfa), 2) / pow(sin(beta), 2) * drhoh;
    temp += -1.0 / pow(tbeta, 2) * drhoa;
    double drho2h = pow((3 * gf * pow(mt, 2) / 8 / pow(pi, 2) / sqrt(2.0)), 2) / 3 * temp;

    //
    // Two loop qcd corrections to the stop/sbottom contributions
    // ---------------------------------------------------------------------------------------------------------------

    double test = 0.0;
    test = pow(ct, 2) * (pow(cb, 2) * su_frho(mst1, msb1) + pow(sb, 2) * su_frho(mst1, msb2));
    test += +pow(st, 2) * (pow(cb, 2) * su_frho(mst2, msb1) + pow(sb, 2) * su_frho(mst2, msb2));
    test += -pow(ct, 2) * pow(st, 2) * su_frho(mst1, mst2) - pow(cb, 2) * pow(sb, 2) * su_frho(msb1, msb2);
    double drho2s = 3 * gf / (8 * pow(pi, 2) * sqrt(2.0)) * 2 * alphas / 3 / pi * (1.0 + pow(pi, 2) / 3) * test;



    double drho2 = drho2h + drho2f + drho2s;
    double drho = (pizz / pow(mz, 2) - piww / pow(mw, 2)) / (1.0 + pizz / pow(mz, 2)) + drho2;
    double rhohat = 1.0 / (1.0 - drho);

    //
    // Then we calculate deltar, first evaluating the higher orders
    // Ref : Eq(C5), Eq(C12)
    // ---------------------------------------------------------------------------------------------------------------

    double dr2f = (*alphadr) / 4 / pi / sw2 / cw2 * alphas / pi * (2.1450 * pow(mt, 2) / pow(mz, 2) + 0.5750 * log(mt / mz) - 0.2240 - 0.1440 * pow(mz, 2) / pow(mt, 2));
    double drvb = rhohat * (*alphadr) / 4 / pi / sw2 * (6.0 + log(cw2) / sw2 * (7.0 / 2 - 5.0 / 2 * sw2 - sw2 * (5.0 - 3.0 / 2)));

    //
    // (drvb is the non-universal pure sm contribution: its contribution is about 0.01 thus non-negligible in principle)
    // Ref : Eq(C6), Eq(C3)
    // ---------------------------------------------------------------------------------------------------------------

    double dr1loop = rhohat * piww0 / pow(mw, 2) - pizz / pow(mz, 2) + drvb;
    double dr2h = -drho2h * rhohat * (1.0 - dr1loop);
    double deltar = dr1loop + dr2h + dr2f;

    //
    // Now calculate sin^2(theta_w) by solving the usual equation:
    // Ref : Eq(C3)
    // ---------------------------------------------------------------------------------------------------------------

    double deter = (*alphadr) * pi / sqrt(2.0) / pow(mz, 2) / gf / (1.0 - deltar);
    *sw2dr = (1.0 - sqrt(1.0 - 4 * deter)) / 2;
}
