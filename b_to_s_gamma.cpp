#include <stdio.h>
#include <math.h>
#include "b_to_s_gamma.h"
#include "variables.h"
#include "numericx.h"
#include "qcd_running.h"

static double zfunz;

// B-physics Higgs couplings: Fortran /bs_hig/, separate from MSSM soft terms.
static double bs_au;
static double bs_ad;




//
// ---------------------------------------------------------------------------------------------------

//
//  B -> sp in supersymmetry: large contributions beyond the leading order
//  arXiv:hep-ph/0009337v2  (Eq. 5)
// --------------------------------------------------------------------------------------
double ff1(double x)
{

    if (fabs(x - 1.0) > 1.0e-3)
    {
        double d = 1. / pow((x - 1), 3);
        double dg = log(x) / pow((x - 1), 4);
        return x * (7 - 5 * x - 8 * x * x) * d / 24.0 + x * x * (3 * x - 2) * dg / 4.0;
    }
    else
        return -5.0 / 48.0;
}


//
//  arXiv:hep-ph/0009337v2  (Eq. 6)
// --------------------------------------------------------------------------------------
double fg1(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
    {
        double d = 1. / pow((x - 1), 3);
        double dg = log(x) / pow((x - 1), 4);
        return x * (2 + 5 * x - x * x) * d / 8.0 - 3 * x * x * dg / 4.0;
    }
    else
        return -1.0 / 16.0;
}


//
//  arXiv:hep-ph/0009337v2  (Eq. 7)
// --------------------------------------------------------------------------------------
double ff2(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
    {
        double d = 1.0 / pow((x - 1), 2);
        double dg = log(x) / pow((x - 1), 3);
        return x * (3.0 - 5.0 * x) * d / 12.0 + x * (3.0 * x - 2.0) * dg / 6.0;
    }
    else
    {
        return -7.0 / 36.0;
    }
}


//
//  arXiv:hep-ph/0009337v2  (Eq. 8)
// --------------------------------------------------------------------------------------
double fg2(double x)
{
    if (fabs(x - 1.) > 1.0e-2)
    {
        double d = 1.0 / pow((x - 1), 2);
        double dg = log(x) / pow((x - 1), 3);
        return x * (3.0 - x) * d / 4.0 - x * dg / 2.0;
    }
    else
        return -1.0 / 6.0;
}


//
//  arXiv:hep-ph/0009337v2  (Eq. 21)
// --------------------------------------------------------------------------------------
double ff3(double x)
{
    return 2.0 / 3.0 * (1 - 1.0 / x) * ff1(x) + ff2(x) + 23.0 / 36.0;
}


//
//  arXiv:hep-ph/0009337v2  (Eq. 22)
// --------------------------------------------------------------------------------------
double fg3(double x)
{
    return 2.0 / 3.0 * (1 - 1.0 / x) * fg1(x) + fg2(x) + 1.0 / 3.0;
}


double ff(double x)
{
    double b[13];
    double z = -log(1.0 - x);
    b[1] = -.50;
    b[2] = 1.0 / 6.0;
    b[3] = 0.0;
    b[4] = -1.0 / 30.0;
    b[5] = 0.0;
    b[6] = 1.0 / 42.0;
    b[7] = 0.0;
    b[8] = -1.0 / 30.0;
    b[9] = 0.0;
    b[10] = 5.0 / 66.0;
    b[11] = 0.0;
    b[12] = -691.0 / 2730.0;
    double cc = z;
    double sum = z;
    for (int i = 1; i <= 12; i++)
    {
        cc = cc * z / (i + 1.0);
        sum = sum + b[i] * cc;
    }
    return sum;
}


//
//  Calculating the Spence Function
//  https://arxiv.org/pdf/hep-ph/9710335  (Used in maany equations Li_2(x))
// --------------------------------------------------------------------------------------
double sp(double x)
{
    double sp1;
    if (x >= -1.0 && x <= 0.50)
        sp1 = ff(x);
    else if (x > 0.50 && x < 1.0)
        sp1 = -ff(1.0 - x) + pi * pi / 6.0 - log(x) * log(1.0 - x);
    else if (x < -1.0)
        sp1 = -ff(1.0 / x) - pi * pi / 6 - 0.50 * pow(log(-x), 2);
    else
        printf("\nError in dilog : %e", x);

    return sp1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 38)
// -------------------------------------------------------------------------------------
double fgsm(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double x2 = x * x;
        double x3 = x2 * x;
        double x4 = x3 * x;
        double x5 = x4 * x;
        double d4 = pow((x - 1), 4);
        double d5 = d4 * (x - 1);
        double spx = sp(1 - 1.0 / x);
        double xl = log(x);
        double xl2 = xl * xl;
        double fgsm1 = (-4 * x4 + 40 * x3 + 41 * x2 + x) * spx / (6 * d4) + (-17 * x3 - 31 * x2) * xl2 / (2 * d5) + (-210 * x5 + 1086 * x4 + 4893 * x3 + 2857 * x2 - 1994 * x + 280) * xl / (216 * d5);
        return fgsm1 + (737 * x4 - 14102 * x3 - 28209 * x2 + 610 * x - 508) / (1296 * d4);
    }
    else
        return -9821.0 / 12960.0;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 37)
// -------------------------------------------------------------------------------------
double ffsm(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double x2 = x * x;
        double x3 = x2 * x;
        double x4 = x3 * x;
        double x5 = x4 * x;
        double d4 = pow((x - 1), 4);
        double d5 = d4 * (x - 1);
        double spx = sp(1 - 1. / x);
        double xl = log(x);
        double xl2 = xl * xl;
        double ffsm1 = (-16 * x4 - 122 * x3 + 80 * x2 - 8 * x) * spx / (9 * d4) + (6 * x4 + 46 * x3 - 28 * x2) * xl2 / (3 * d5) + (-102 * x5 - 588 * x4 - 2262 * x3 + 3244 * x2 - 1364 * x + 208) * xl / (81 * d5);
        return ffsm1 + (1646 * x4 + 12205 * x3 - 10740 * x2 + 2509 * x - 436) / (486 * d4);
    }
    else
        return -3451.0 / 9720.0;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 60).
// So terms are slightly changed based on SUSPECT. Need some references for those terms
// -------------------------------------------------------------------------------------
double ffh(double wth)
{
    double th = wth;
    if (fabs(wth - 1) < 1.0e-3)
        th = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;
    double temp = 4.0 * (7.0 * th - 13.0 * th * th + 2.0 * pow(th, 3)) / (3.0 * pow((-1.0 + th), 3));
    temp += 16.0 * (-3.0 * th + 7.0 * th * th - 2.0 * pow(th, 3)) * sp(1.0 - 1.0 / th) / (9.0 * pow((-1.0 + th), 3));
    temp += 8.0 * (-3.0 * th - th * th + 12.0 * pow(th, 3) - 2.0 * pow(th, 4)) * log(th) / (9.0 * pow((-1.0 + th), 4));
    temp += 4.0 * (8.0 * th - 14.0 * th * th - 3.0 * pow(th, 3)) * pow(log(th), 2) / (9.0 * pow((-1.0 + th), 4));
    double ffh1 = bs_ad * bs_au * (temp);
    temp = (893.0 * th - 5706.0 * th * th + 7785.0 * pow(th, 3) - 1244 * pow(th, 4)) / (486.0 * pow((-1.0 + th), 4));
    temp += 2.0 * (18.0 * th * th - 37.0 * pow(th, 3) + 8.0 * pow(th, 4)) * sp(1.0 - 1.0 / th) / (9.0 * pow((-1.0 + th), 4));
    temp += 2.0 * (-56.0 * th + 266.0 * pow(th, 2) - 183.0 * pow(th, 3) - 192.0 * pow(th, 4) + 21.0 * pow(th, 5)) * log(th) / (81.0 * pow((-1.0 + th), 5));
    temp += 2.0 * (-14.0 * th * th + 23.0 * pow(th, 3) + 3.0 * pow(th, 4)) * pow(log(th), 2) / (9.0 * pow((-1.0 + th), 5));
    ffh1 += bs_au * bs_au * (temp);
    return ffh1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 62).
// So terms are slightly changed based on SUSPECT. Need some references for those terms
// -------------------------------------------------------------------------------------
double fgh(double wth)
{
    double th = wth;
    if (fabs(wth - 1.0) < 1.0e-3)
        th = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;

    double temp = (143.0 * th - 44.0 * th * th + 29.0 * pow(th, 3)) / (8.0 * pow((-1.0 + th), 3));
    temp += (-36.0 * th + 25.0 * th * th - 17.0 * pow(th, 3)) * sp(1.0 - 1.0 / th) / (6.0 * pow((-1.0 + th), 3));
    temp += (-3.0 * th - 187.0 * th * th + 12.0 * pow(th, 3) - 14.0 * pow(th, 4)) * log(th) / (12.0 * pow((-1.0 + th), 4));
    temp += (19.0 * th + 17.0 * th * th) * pow(log(th), 2) / (3.0 * pow((-1.0 + th), 4));
    double fgh1 = bs_ad * bs_au * (temp);

    temp = (1226.0 * th - 18423.0 * th * th + 7866.0 * pow(th, 3) - 4493.0 * pow(th, 4)) / (1296.0 * pow((-1.0 + th), 4));
    temp += (30.0 * pow(th, 2) - 17.0 * pow(th, 3) + 13.0 * pow(th, 4)) * sp(1.0 - 1.0 / th) / (6.0 * pow((-1.0 + th), 4));
    temp += (-238.0 * th + 847.0 * pow(th, 2) + 1335.0 * pow(th, 3) + 318.0 * pow(th, 4) + 42.0 * pow(th, 5)) * log(th) / (216.0 * pow((-1.0 + th), 5));
    temp += -(31.0 * th * th + 17.0 * pow(th, 3)) * pow(log(th), 2.0) / (6.0 * pow((-1.0 + th), 5));

    fgh1 += bs_au * bs_au * (temp);
    return fgh1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 63).
// -------------------------------------------------------------------------------------

double fghlog(double wth)
{
    double th = wth;

    if (fabs(wth - 1) < 1.0e-3)
        th = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;

    double temp = ((-81.0 * th + 16.0 * pow(th, 2) - 7.0 * pow(th, 3)) / (6.0 * pow((-1.0 + th), 3)) + (19.0 * th + 17.0 * pow(th, 2)) * log(th) / (3.0 * pow((-1.0 + th), 4)));
    double fghlog1 = bs_ad * bs_au * temp;
    temp = (38.0 * th + 261.0 * pow(th, 2) - 18.0 * pow(th, 3) + 7.0 * pow(th, 4)) / (36.0 * pow((-1.0 + th), 4)) - (31.0 * pow(th, 2) + 17.0 * pow(th, 3)) * log(th) / (6.0 * pow((-1.0 + th), 5));
    fghlog1 += pow(bs_au, 2) * temp;
    return -fghlog1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 61).
// -------------------------------------------------------------------------------------
double ffhlog(double wth)
{
    double th = wth;
    if (fabs(wth - 1) < 1.0e-3)
        th = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;

    double temp = 2.0 * (-21.0 * th + 47.0 * pow(th, 2) - 8.0 * pow(th, 3)) / (9.0 * pow((-1.0 + th), 3));
    temp += 4.0 * (8.0 * th - 14.0 * pow(th, 2) - 3.0 * pow(th, 3)) * log(th) / (9.0 * pow((-1.0 + th), 4));

    double ffhlog1 = bs_ad * bs_au * temp;

    temp = (31.0 * th + 18.0 * pow(th, 2) - 135.0 * pow(th, 3) + 14.0 * pow(th, 4)) / (27.0 * pow((-1.0 + th), 4));
    temp += 2.0 * (-14.0 * pow(th, 2) + 23.0 * pow(th, 3) + 3.0 * pow(th, 4)) * log(th) / (9.0 * pow((-1.0 + th), 5));
    ffhlog1 += pow(bs_au, 2) * temp;

    return -ffhlog1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 64).
// -------------------------------------------------------------------------------------
double eh(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double d = 1.0 / pow((x - 1.0), 3);
        double dg = log(x) / pow((x - 1.0), 4);
        return x * (16 - 29 * x + 7 * x * x) * d / 36.0 + x * (3 * x - 2) * dg / 6.0;
    }
    else
        return 1.0 / 8.0;
}


//
// https://arxiv.org/pdf/hep-ph/0009337 (Eq. 12).
// -------------------------------------------------------------------------------------
double h2(double x, double y)
{
    if (fabs(x - y) > 1.0e-2)
    {
        if (fabs(x - 1.0) < 1.0e-2)
            return 1.0 / (-1 + y) - y * log(y) / pow((-1 + y), 2);
        else
        {
            if (fabs(y - 1.0) < 1.0e-2)
                return 1.0 / (-1 + x) - x * log(x) / pow((-1 + x), 2);
            else
                return x * log(x) / ((1 - x) * (x - y)) + y * log(y) / ((1 - y) * (-x + y));
        }
    }
    else
    {
        if (fabs(x - 1.0) < 1.0e-2)
            return -1 / 2.0;
        else
            return 1.0 / (1 - x) + log(x) / pow((-1 + x), 2);
    }
    return 0;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 39)
// ---------------------------------------------------------------------------------
double ffsmlog(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double diff = (-x * (18 * x * x + 30 * x - 24) * log(x) + 47 * x * x * x - 63 * x * x + 9 * x + 7) / 24.0 / pow((x - 1), 5);
        return 8 * x * diff + 16.0 / 3.0 * ff1(x) - 16.0 / 9.0 * fg1(x) + 208.0 / 81.0;
    }
    else
        return 1369.0 / 810.0;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 40)
// ---------------------------------------------------------------------------------
double fgsmlog(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double diff = (6 * x * (1 + x) * log(x) - x * x * x - 9 * x * x + 9 * x + 1) / 4.0 / pow((x - 1), 5);
        return 8 * x * diff + 14. / 3.0 * fg1(x) + 35. / 27.0;
    }
    else
        return 869.0 / 1080.0;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq. 36)
// ---------------------------------------------------------------------------------
double esm(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double d = 1.0 / pow((x - 1), 3);
        double dg = log(x) / pow((x - 1), 4);
        double esm1 = x * (-18 + 11 * x + x * x) * d / 12.0 + x * x * (15 - 16 * x + 4 * x * x) * dg / 6.0;
        return esm1 - 2.0 / 3.0 * log(x);
    }
    else
        return 43.0 / 72.0;
}


//
// https://arxiv.org/pdf/hep-ph/9612313 (Eq. 23, Eq. 24)
// -------------------------------------------------------------------------------------
double asf(double x)
{
    //     CALCOLA ALPHA_S (X)
    //     NB it uses 5 flavors for x<mt and 6 if x>=mt

    double fn = 5.0;
    double b0 = 11.0 - 2 * fn / 3.0;
    double b1 = 102.0 - 38. * fn / 3.0;
    double vvv = 1 - b0 * asc / (2 * pi) * log(zm1 / x);
    double asf1, ast1;

    if (ioc == 0)
        asf1 = asc / vvv;
    else
        asf1 = asc / vvv * (1 - b1 / b0 * asc / (4 * pi * vvv) * log(vvv));

    if (x > tc)
    {
        vvv = 1 - b0 * asc / (2 * pi) * log(zm1 / tc);

        if (ioc == 0)
            ast1 = asc / vvv;
        else
            ast1 = asc / vvv * (1 - b1 / b0 * asc / (4 * pi * vvv) * log(vvv));

        double b0t = b0 - 2.0 / 3.0;
        double b1t = b1 - 38.0 / 3.0;
        vvv = 1 - b0t * ast1 / (2 * pi) * log(tc / x);

        if (ioc == 0)
            asf1 = ast1 / vvv;
        else
            asf1 = ast1 / vvv * (1 - b1t / b0t * ast1 / (4 * pi * vvv) * log(vvv));
    }
    return asf1;
}


//
// https://arxiv.org/pdf/hep-ph/9710335 (Eq 32)
// ------------------------------------------------------------------------------
double runt(double x)
{
    // CALCOLA M_top^{running} (X)

    double fn;
    if (x <= tc)
        fn = 5.0;
    else
        fn = 6.0;

    b0 = 11.0 - 2 * fn / 3.0;
    b1 = 102.0 - 38.0 * fn / 3.0;
    double g0 = 8.0;
    double g1 = 404.0 / 3.0 - 40 * fn / 9.0;
    double asx = asf(x);
    double ast = asf(tc);
    double rrr = tc * pow((asx / ast), (g0 / (2 * b0)));

    if (ioc == 0)
        return rrr;

    double corr = 1 + ast * g0 / (4 * pi * 2 * b0) * (-b1 / b0 + g1 / g0) * (asx / ast - 1);
    // this is the relation between mpole/mt(mpole)
    // this is the relation between mpole/mtrun(mtrun)
    double pol = 1 + 4 * ast / (3 * pi) + 8.2430 * pow((ast / pi), 2);
    // this is the 1loop order result
    return rrr * corr / pol;
}


double h3(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
        return 2.0 * x * log(x) / (1 - x);
    return -2.0;
}


double h4(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
        return 2.0 * log(x) / (1 - x);
    return -2.0;
}


double gg7(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
    {
        double d = 1.0 / pow((x - 1), 3);
        double dg = log(x) / pow((x - 1), 4);
        return -(23 - 67 * x + 50 * x * x) * d / 36.0 + x * (2 - 7 * x + 6 * x * x) * dg / 6.0;
    }
    else
        return 3.0 / 8.0;
}


double gg8(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double d = 1.0 / pow((x - 1), 3);
        double dg = log(x) / pow((x - 1), 4);
        return -(4 - 5 * x - 5 * x * x) * d / 12.0 + x * (1 - 2 * x) * dg / 2.0;
    }
    else
        return 1.0 / 8.0;
}


double ffs1(double wth)
{
    double x = wth;
    if (fabs(wth - 1.0) < 1.0e-3)
        x = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;
    double ffs11 = (-4.0 * (-5.0 + 3.0 * x)) / (9.0 * pow((-1.0 + x), 2));
    ffs11 += (16.0 * (3.0 - 7.0 * x) * x * sp(1.0 - 1.0 / x)) / (9.0 * pow((-1.0 + x), 3));
    ffs11 += (4.0 * (4.0 - 30.0 * x + 40.0 * x * x) * log(x)) / (9.0 * pow((-1.0 + x), 3));
    ffs11 += (16.0 * (1.0 - 3.0 * x) * x * pow(log(x), 2)) / (9.0 * pow((-1.0 + x), 3));
    return ffs11;
}


double ffs5(double wth)
{
    double x = wth;
    if (fabs(wth - 1.0) < 1.0e-3)
        x = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;
    double ffs51 = (-85.0 + 347.0 * x - 526.0 * x * x) / (243.0 * pow((-1.0 + x), 3));
    ffs51 += (4.0 * x * (-8.0 + 13.0 * x + 6.0 * x * x) * sp(1.0 - 1.0 / x)) / (9.0 * pow((-1.0 + x), 4));
    ffs51 += (4.0 * (-20.0 + 126.0 * x - 144.0 * x * x - 39.0 * x * x * x) * log(x)) / (81.0 * pow((-1.0 + x), 4));
    ffs51 += (2.0 * x * (-10.0 + 21. * x) * pow(log(x), 2)) / (9.0 * pow((-1.0 + x), 4));
    return ffs51;
}


double fgs1(double wth)
{
    double x = wth;
    if (fabs(wth - 1.0) < 1.0e-3)
        x = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;
    double fgs11 = (61.0 - 39.0 * x) / (12.0 * pow((-1.0 + x), 2));
    fgs11 += (4.0 * x * (3.0 + 4.0 * x) * sp(1.0 - 1.0 / x)) / (3. * pow((-1.0 + x), 3));
    fgs11 += ((7.0 - 60.0 * x - 14.0 * x * x) * log(x)) / (6.0 * pow((-1.0 + x), 3));
    fgs11 += (14.0 * x * pow(log(x), 2)) / (3.0 * pow((-1.0 + x), 3));
    return fgs11;
}


double fgs5(double wth)
{
    double x = wth;
    if (fabs(wth - 1.0) < 1.0e-3)
        x = 1.0 + sign(1.0, (wth - 1.0)) * 1.0e-3;

    double fgs51 = (-1210.0 + 437.0 * x + 1427.0 * x * x) / (648.0 * pow((-1.0 + x), 3));
    fgs51 += -(x * (49.0 + 46.0 * x + 9.0 * x * x) * sp(1.0 - 1.0 / x)) / (12.0 * pow((-1.0 + x), 4));
    fgs51 += +((-85.0 + 603.0 * x + 387.0 * x * x - 78.0 * x * x * x) * log(x)) / (108.0 * pow((-1.0 + x), 4));
    fgs51 += -(13.0 * x * pow(log(x), 2)) / (3.0 * pow((-1.0 + x), 4));
    return fgs51;
}


double h1fun(double x)
{
    if (fabs(x - 1.0) > 1.0e-2)
        return 1.0 / (1 - x) + (2 * x - x * x) * log(x) / pow((1 - x), 2);
    return -1.0 / 2.0;
}


//
// NB there is a misprint in Gabrielli-Giudice a factor2
// moreover this corresponds to E(1/x) in GG notation
//---------------------------------------------------------------

double echi(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
    {
        double d = 1.0 / pow((x - 1.0), 3);
        double dg = log(x) / pow((x - 1.0), 4);
        return x * (11.0 - 7.0 * x + 2.0 * x * x) * d / 18.0 - x * dg / 3.0;
    }
    else
        return 1.0 / 12.0;
}


//
// in the following function we have used h1(0)=1 and h2(1,1)=-1/2
//--------------------------------------------------------------------

double utd(double sqd1)
{
    double t1 = pow((stophc / glc), 2);
    double d1 = pow((sqd1 / glc), 2);
    double sst = sin(pi * xstopc);
    double cst = cos(pi * xstopc);

    double tlr = sst * cst * (pow(stophc, 2) - pow(stoplc, 2));
    return -h1fun(d1) / 2.0 + (cst * cst * h1fun(t1) + sst * sst) / 2.0 - (tlr / tc) * h4(t1) / glc + (tlr / tc) * (cst * cst * h4(d1) - sst * sst) / glc;
}


//*************************************************************************
// for the checks h1[x_]:= 1/(1-x) + (2x-x^2) Log[x]/(1-x)^2
// h4[x_]:= 2 Log[x]/(1-x)
//*************************************************************************

double udd(double sqd1, double sqd2) // to be checked
{
    double t1 = pow((stophc / glc), 2);
    double d1 = pow((sqd1 / glc), 2);
    double d2 = pow((sqd2 / glc), 2);
    double tb = 1.0 / bs_au;
    double sst = sin(pi * xstopc);
    double cst = cos(pi * xstopc);
    //  here we set Ad= At   ! corrected with true Ad now (jlk):
    //  double tlr = sst * cst * (pow(stophc, 2) - pow(stoplc, 2));
    //        aad= tlr/tc + amuc/tb
    double aad = bs_ad;

    double udd1 = h1fun(d1) / 2.0 - (cst * cst * h1fun(t1) + sst * sst) / 2.0 - 2.0 * (aad - amuc * tb) / glc * h2(d1, d2);
    udd1 += 2.0 * (aad - amuc * tb) / glc * (cst * cst * h2(t1, d2) + sst * sst * h4(d2) / 2.0);

    return udd1;
}


//
// in the paper this is H_td
//----------------------------------------------------------------------
double ftd(double sqd1) // checked
{
    double t1 = pow((stophc / glc), 2);
    double d1 = pow((sqd1 / glc), 2);
    double sst = sin(pi * xstopc);
    double cst = cos(pi * xstopc);
    double tlr = sin(xstopc * pi) * cos(xstopc * pi) * (pow(stophc, 2) - pow(stoplc, 2));

    return -h1fun(d1) / 2.0 + (pow(cst, 2) * h1fun(t1) + pow(sst, 2)) / 2.0 - (tlr / tc) * h4(t1) / glc + (tlr / tc + amuc * (bs_au + 1.0 / bs_au)) * (pow(cst, 2) * h4(d1) - pow(sst, 2)) / glc;
}


//
// In the paper this is H_d
//--------------------------------------------------------------
double fdd(double sqd1, double sqd2) // to be checked
{
    double t1 = pow((stophc / glc), 2);
    double d1 = pow((sqd1 / glc), 2);
    double d2 = pow((sqd2 / glc), 2);
    double sst = sin(pi * xstopc);
    double cst = cos(pi * xstopc);
    double tb = 1.0 / bs_au;
    // here we set Ad= At  ! corrected with true Ad coupling now (jlk)
    // double tlr = sin(xstopc * pi) * cos(xstopc * pi) * (pow(stophc, 2) - pow(stoplc, 2));
    double aad = bs_ad;

    double fdd1 = h1fun(d1) / 2.0 - (pow(cst, 2) * h1fun(t1) + pow(sst, 2)) / 2.0 - 2.0 * (aad - amuc * tb) / glc * h2(d1, d2);
    fdd1 += 2.0 * (aad + amuc / tb) / glc * (pow(cst, 2) * h2(t1, d2) + pow(sst, 2) * h4(d2) / 2.0);

    return fdd1;
}


//
//  Here there are functions which are useful for the derivation of
//  the ckm elements from fit
//-----------------------------------------------------------------------
double aab(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
        return (-4 + 15 * x - 12 * x * x + x * x * x + 6 * x * x * log(x)) / (4.0 * pow((-1 + x), 3));
    else
        return 3.0 / 4.0;
}


double gboxh(double x)
{
    if (fabs(x - 1.0) > 1.0e-3)
        return (-1 + x * x - 2 * x * log(x)) / pow((-1 + x), 3);
    else
        return 1.0 / 3.0;
}


double fpbox(double x, double y)
{
    if (fabs(x - y) > 1.0e-3)
        return (-1 + x - log(x)) / (pow((-1.0 + x), 2) * (-x + y)) + (x * log(x) / (-1 + x) + y * log(y) / (1 - y)) / pow((x - y), 2);
    else
        return (-1 + x * x - 2 * x * log(x)) / (2 * pow((-1 + x), 3) * x);
}


double gpbox(double x, double y)
{
    if (fabs(x - y) > 1.0e-3)
    {
        if (fabs(y - 1) > 1.0e-3)
            return (3 - 4 * x + x * x + 4 * x * log(x) - 2 * x * x * log(x)) / (2.0 * pow((-1 + x), 2) * (-x + y)) - (3 * (-x + y) / 2.0 + x * x * log(x) / (-1 + x) + y * y * log(y) / (1 - y)) / pow((x - y), 2);
        else
            return (-1 + x * x - 2 * x * log(x)) / pow((-1 + x), 3);
    }
    else
    {
        if (fabs(x - 1) > 1.0e-3)
            return (3 / 2 - 2 * x + x * x / 2 + log(x)) / pow((-1 + x), 3);
        else
            return 1.0 / 3.0;
    }
}


double deltat2(double sqd1) // checked
{
    double t1 = pow((stophc / glc), 2);
    double d1 = pow((sqd1 / glc), 2);

    double tlr = sin(xstopc * pi) * cos(xstopc * pi) * (pow(stophc, 2) - pow(stoplc, 2));
    return 3.0 + h3(d1) + h1fun(t1) / 2.0 - (tlr / tc) * h4(t1) / glc;
}


double delta2(double sqd1, double sqd2) //  checked
{

    double d1 = pow((sqd1 / glc), 2);
    double d2 = pow((sqd2 / glc), 2);
    double tb = 1.0 / bs_au;
    // double tlr = sin(xstopc * pi) * cos(xstopc * pi) * (pow(stophc, 2) - pow(stoplc, 2));
    // aad= tlr/tc + amuc/tb  ! corrected with true Ad now (jlk):
    double aad = bs_ad;

    double ctt = cos(xstopc * pi) / sin(xstopc * pi);
    return h3(d2) * (1 - ctt * tc * glc / pow(sqd2, 2)) + 5. / 2.0 + (h1fun(d1) + h1fun(d2)) / 2.0 - 2.0 * (aad - amuc * tb) * h2(d1, d2) / glc;
    // left over from a test?
    // delta2= - 2.d0*(-amuc*tb)*h2(d1,d2)/glc
}


double ww(double sq1, double sq2) // checked
{
    double x = pow((sq1 / glc), 2);
    double y = pow((sq2 / glc), 2);
    if (fabs(x - y) > 1.0e-3)
    {
        if (fabs(x - 1.0) < 1.0e-3)
            return (1 + 5 * y) / (2 * (1 - y)) + y * (2 + y) * log(y) / pow((-1 + y), 2);
        else
        {
            if (fabs(y - 1.0) < 1.0e-3)
                return (1 + 5 * x) / (2 * (1 - x)) + x * (2 + x) * log(x) / pow((-1 + x), 2);
            else
                return (x + y - 2 * x * y) / ((-1 + x) * (-1 + y)) + (x * x * x - 2 * x * y + x * x * y) * log(x) / (pow((-1 + x), 2) * (x - y)) + (2 * x * y - x * y * y - y * y * y) * log(y) / ((x - y) * pow((-1 + y), 2));
        }
    }
    else
        return 0.0;
}


double delta1(double sq) // checked
{

    //	double glc = 0;
    double x = pow((sq / glc), 2);
    return -3.0 / 4.0 - h1fun(x) / 2.0;
    // + 2.0 * sst * cst * tc / glc;
    // The last term has been neglected according to the paper
}


//
//
//       Input:
//       imod        SM (0), Two Higgs (1), SUSY (2)
//       io          LO (io=0) NLO (io=1)
//       nlosusy     susy coeff at LO (=0) or NLO (=1)
//       ihv         if nlosusy=1: 1= heavy sqk/gluino case (new paper),
//                                 0= light stop_R case (old paper)
//       scw         matching scale
//       as          alpha_s (M_Z)
//       t           pole top mass
//       h           Higgs mass
//       tanb        tan(beta)
//       stopl       lighter stop mass
//       stoph       heavier stop mass
//       xstop       stop mixing angle (in units of PI)
//       sb1,sb2     sbottom masses
//       xsbot       sbottom mixing angle (in units of PI)
//       sqk         common left-squark mass
//       gl         mgluino
//       aat        At soft parameter
//       abo        Ab soft parameter
//       amu         MU parameter
//       ch_m         lightest chargino mass
//       u,v         chargino U,V matrices
//       Output:
//       c70         C7 (LO)
//       c71         C7 (NLO)
//       c80         C8 (LO)
//       c81         C8 (NLO)
//       ee          E(x)
//       R           R_delta = Delta_susy/Delta_SM per bbbar boxes
// -------------------------------------------------------------------------------------------

void matching(int imod, int io, int nlosusy, int ihv, double scw, double as, double t, double h, double tanb, double stopl, double stoph, double xstop, double sb1, double sb2, double xsbot, double sqk, double gl, double aat, double abo, double amu, double chm[], const double ubsg[3][3], const double vbsg[3][3], double *c70l, double *c80l, double *c71l, double *c81l, double *eel, double *bboxl)
{

    double c70 = 0.0;
    double c71 = 0.0;
    double c80 = 0.0;
    double c81 = 0.0;
    double ee = 0.0;
    double bbox = 0.0;

    double nem[5], nn[5][5];

    // PARAMETRI DI INPUT
    double wm = 80.4190;

    // ALTRI PARAMETRI
    double sq2 = sqrt(2.0);
    double r23 = 2.0 / 3.0;
    double sinb = tanb / sqrt(1 + tanb * tanb);
    double cosb = sinb / tanb;
    // Initialize the shared B-physics /alp/ and /st/ state before helper calls.
    asc = as;
    tc = t;
    zm1 = 91.1867;
    ioc = io;
    stoplc = stopl;
    stophc = stoph;
    xstopc = xstop;
    amuc = amu;
    glc = gl;

    // SCELTA MODELLO HIGGS
    bs_au = 1.0 / tanb;
    bs_ad = -tanb; // Modello II
    // bs_ad=1./tanb       // Modello I

    // MASSE RUNNING A SCW
    // topr= runt(scw)
    double topr = runm(scw, 6);

    double xt = pow((topr / wm), 2);
    double charged_higgs_ratio = 0.0;
    if (imod >= 1)
        charged_higgs_ratio = pow((topr / h), 2);

    double str[3], sbr[3], tmix[3][3], bmix[3][3];
    double xsqc[3], xstc[3][3];
    if (imod >= 2)
    {
        str[1] = stoph; // no running mass for stops
        str[2] = stopl;

        tmix[1][1] = cos(xstop * pi);
        tmix[1][2] = sin(xstop * pi);
        tmix[2][1] = -tmix[1][2];
        tmix[2][2] = tmix[1][1];

        // cgg add sbottom
        sbr[1] = sb2; // no running mass for sbottoms
        sbr[2] = sb1;
        bmix[1][1] = cos(xsbot * pi);
        bmix[1][2] = sin(xsbot * pi);
        bmix[2][1] = -bmix[1][2];
        bmix[2][2] = bmix[1][1];


        for (int i = 1; i <= 2; i++)
        {
            xsqc[i] = pow((sqk / chm[i]), 2);
            for (int k = 1; k <= 2; k++)
                xstc[k][i] = pow((str[k] / chm[i]), 2);
        }
    }

    // COEFF WILSON A SCW (LO)
    c70 = ff1(xt);
    c80 = fg1(xt);

    // ==> NNB electroweak corrections only for the calculation of c70b
    // be careful that it is not used both here and in the routine bsg
    // c70= c70 *(0.974d0) !-0.005d0)
    // c80= c80 *(0.993d0) ! -0.005d0)

    //Charged-Higgs contribution
    if (imod >= 1)
    {
        c70 = c70 + bs_au * bs_au / 3. * ff1(charged_higgs_ratio) - bs_au * bs_ad * ff2(charged_higgs_ratio);
        c80 = c80 + bs_au * bs_au / 3. * fg1(charged_higgs_ratio) - bs_au * bs_ad * fg2(charged_higgs_ratio);
    }

    double accd[3], yy[3], acc[3][3];
    double c70s, c80s;
    double sint, cost, sbmx, cbmx;
    double c7ll, c8ll, c7sg, c8sg, c7sh, c8sh;
    if (imod >= 2)  //SUSY Contribution
    {
        sint = tmix[1][2];
        cost = tmix[1][1];

        sbmx = bmix[1][2];
        cbmx = bmix[1][1];

        for (int j = 1; j <= 2; j++)
        {
            accd[j] = ubsg[j][2] * wm / (sq2 * cosb * chm[j]);
            yy[j] = vbsg[j][2] * tmix[2][2] * topr / (sq2 * wm * sinb);
            for (int k = 1; k <= 2; k++)
                acc[j][k] = vbsg[j][1] * tmix[k][1] - vbsg[j][2] * tmix[k][2] * topr / (sq2 * wm * sinb);
        }

        c70s = 0.0;
        c80s = 0.0;
        for (int j = 1; j <= 2; j++)
        {
            // NB for the limit of heavy squarks but stop2 comment next4 lines + do k=2,2
            c70s = c70s + r23 * pow(vbsg[j][1], 2) * pow((wm / sqk), 2) * ff1(xsqc[j]);
            c80s = c80s + r23 * pow(vbsg[j][1], 2) * pow((wm / sqk), 2) * fg1(xsqc[j]);
            c70s = c70s + accd[j] * vbsg[j][1] * ff3(xsqc[j]);
            c80s = c80s + accd[j] * vbsg[j][1] * fg3(xsqc[j]);

            for (int k = 1; k <= 2; k++) // k is the stop index
            {
                c70s = c70s - r23 * pow(acc[j][k], 2) * pow((wm / str[k]), 2) * ff1(xstc[k][j]);
                c80s = c80s - r23 * pow(acc[j][k], 2) * pow((wm / str[k]), 2) * fg1(xstc[k][j]);
                c70s = c70s - accd[j] * acc[j][k] * tmix[k][1] * ff3(xstc[k][j]);
                c80s = c80s - accd[j] * acc[j][k] * tmix[k][1] * fg3(xstc[k][j]);
            }
        }
        c70 = c70 + c70s;
        c80 = c80 + c80s;
    }

    // COEFF WILSON A SCW (NLO)
    double ees;
    double g7chi1, g8chi1, g7chi2, g8chi2, g7chi3, g8chi3, g7chi4, g8chi4, c71s, c81s;
    double cf, c71sw, c81sw, c71sp, c81sp, c71sh, c81sh;
    double amsusy, dmb, xx1, xx2, u1, u2, y11, y12, y21, y22, yukt;
    double epsb, epsbew, epsbp, epst;
    double akk, eta;
    double c7imp, c8imp, aacc[3][3];
    double deltaboxs;
    int isb;

    if (io == 1)
    {
        // gg - Standard Model part
        c71 = ffsm(xt) + ffsmlog(xt) * 2 * log(scw / wm); // Eq 35 (https://arxiv.org/pdf/hep-ph/9710335)
        c81 = fgsm(xt) + fgsmlog(xt) * 2 * log(scw / wm); // Eq 35 (https://arxiv.org/pdf/hep-ph/9710335)
        ee = esm(xt);                                     // Eq 36 (https://arxiv.org/pdf/hep-ph/9710335)

        if (imod >= 1)
        {
            // gg - Charged Higgs two-doublets part
            c71 = c71 + ffh(charged_higgs_ratio) + ffhlog(charged_higgs_ratio) * 2 * log(scw / h); // Eq 59 (https://arxiv.org/pdf/hep-ph/9710335)
            c81 = c81 + fgh(charged_higgs_ratio) + fghlog(charged_higgs_ratio) * 2 * log(scw / h); // Eq 59 (https://arxiv.org/pdf/hep-ph/9710335)
            ee = ee + bs_au * bs_au * eh(charged_higgs_ratio);
        }

        if (imod >= 2 && nlosusy == 1)
        {
            // gg - SUSY part: depends on which approximation is valid ...
            c71s = 0.0;
            c81s = 0.0;
            ees = 0.0;
            for (int j = 1; j <= 2; j++)
                ees = ees + pow(acc[j][2], 2) * pow((wm / str[2]), 2) * echi(xstc[2][j]);

            if (ihv == 0) // This is the old light stop_R case
            {
                for (int j = 1; j <= 2; j++)
                {
                    // ees = ees + acc(j,2)**2*(wm/str(2))**2*echi(xstc(2,j))
                    // notice that in the following sqk is used for all the squarks of
                    // light flavors
                    // the functions g7,8chi1,2 are not exactly the same as in the paper
                    // but they are combinations

                    g7chi1 = -8.0 / 9.0 * ff1(xstc[2][j]) * (-1.0 + 6.0 * log(glc / chm[j]) + 2.0 * delta1(sqk)) - 4 / 9.0 * echi(xstc[2][j]) + xstc[2][j] * ffs5(xstc[2][j]) + 32. * (fg1(xstc[2][j]) - 3. * ff1(xstc[2][j])) * 2 * log(scw / chm[j]) / 27.0;
                    g8chi1 = -8.0 / 9.0 * fg1(xstc[2][j]) * (-1.0 + 2. * delta1(sqk) + 6.0 * log(glc / chm[j])) - 1 / 6.0 * echi(xstc[2][j]) + xstc[2][j] * fgs5(xstc[2][j]) - 28. * fg1(xstc[2][j]) * 2 * log(scw / chm[j]) / 9.0;
                    g7chi2 = -4.0 / 3.0 * ff3(xstc[2][j]) * (2. * delta1(sqk) + delta2(sqk, sqk) - 2.0) - ffs1(xstc[2][j]) + 16. * (fg3(xstc[2][j]) - 3. * ff3(xstc[2][j])) * 2 * log(scw / chm[j]) / 9.0;
                    g8chi2 = -4.0 / 3.0 * fg3(xstc[2][j]) * (2. * delta1(sqk) + delta2(sqk, sqk) - 2.0) - fgs1(xstc[2][j]) - 14. * fg3(xstc[2][j]) * 2 * log(scw / chm[j]) / 3.0;
                    g7chi3 = 8.0 / 9.0 * ff1(xstc[2][j]) * (12. * log(scw / glc) + 2.0 * deltat2(sqk) - 2.0);
                    g8chi3 = 8.0 / 9.0 * fg1(xstc[2][j]) * (12. * log(scw / glc) + 2.0 * deltat2(sqk) - 2.0);
                    g7chi4 = 4.0 / 3.0 * ff3(xstc[2][j]) * (6. * log(scw / glc) + deltat2(sqk) - 1.0);
                    g8chi4 = 4.0 / 3.0 * fg3(xstc[2][j]) * (6. * log(scw / glc) + deltat2(sqk) - 1.0);
                    c71s = c71s + pow(acc[j][2], 2) * pow((wm / str[2]), 2) * g7chi1 + accd[j] * tmix[2][1] * acc[j][2] * g7chi2 + acc[j][2] * yy[j] * pow((wm / str[2]), 2) * g7chi3 + accd[j] * yy[j] * tmix[2][1] * g7chi4;
                    c81s = c81s + pow(acc[j][2], 2) * pow((wm / str[2]), 2) * g8chi1 + accd[j] * tmix[2][1] * acc[j][2] * g8chi2 + acc[j][2] * yy[j] * pow((wm / str[2]), 2) * g8chi3 + accd[j] * yy[j] * tmix[2][1] * g8chi4;
                }
                // additional contributions from shifts of SM and 2HDM
                // NB in ..sw we use ww(sqk,0)=1/2 for sqk=mgl
                cf = 4.0 / 3.0;
                c71sw = cf * (pow(tmix[1][1], 2) * ww(sqk, stophc) + pow(tmix[1][2], 2) / 2.0) * gg7(xt);
                c81sw = cf * (pow(tmix[1][1], 2) * ww(sqk, stophc) + pow(tmix[1][2], 2) / 2.0) * gg8(xt);
                c71sp = cf * (2 * utd(sqk) * ff1(xt) / 3.0 - (utd(sqk) + udd(sqk, sqk)) * ff2(xt));
                c81sp = cf * (2 * utd(sqk) * fg1(xt) / 3.0 - (utd(sqk) + udd(sqk, sqk)) * fg2(xt));
                c71sh = cf * (2 * pow(bs_au, 2 / 3.0) * ftd(sqk) * ff1(charged_higgs_ratio) + (ftd(sqk) + fdd(sqk, sqk)) * ff2(charged_higgs_ratio));
                c81sh = cf * (2 * pow(bs_au, 2 / 3.0) * ftd(sqk) * fg1(charged_higgs_ratio) + (ftd(sqk) + fdd(sqk, sqk)) * fg2(charged_higgs_ratio));

                // if you want to have only LO susy coeff comment the following 3 lines
                c71 = c71 + c71s + c71sw + c71sp + c71sh;
                c81 = c81 + c81s + c81sw + c81sp + c81sh;
            }

            else if (ihv == 1) // This is the new heavy colored particles case
            {
                // LARGE LOGS ONLY (ex large tanb scenario)
                // NNB Msusy is set HERE!!!
                // amsusy= 1200.d0 ! msusy, to be set equal to average?
                amsusy = sqk; // set equal to average squark mass

                //  NB in dmb H2=-1/2 this is true only for degenerate sbottoms!!
                dmb = asf(amsusy) / pi / 3.0 * amuc * tanb / glc;

                //  notation as in the new paper
                xx1 = pow((sb1 / glc), 2);
                xx2 = pow((sb2 / glc), 2);
                u1 = pow((stophc / glc), 2);
                u2 = pow((stoplc / glc), 2);
                y11 = pow((stophc / chm[1]), 2);
                y12 = pow((stophc / chm[2]), 2);
                y21 = pow((stoplc / chm[1]), 2);
                y22 = pow((stoplc / chm[2]), 2);
                yukt = 0.650 * runt(amsusy) / wm / sq2;

                epsb = -asf(amsusy) * 2.0 / 3.0 / pi * amuc / glc * h2(xx1, xx2);
                epsbew = -pow((yukt / 4 / pi), 2) * aat / chm[1] * ubsg[1][2] * vbsg[1][2] * h2(y11, y21) - pow((yukt / 4 / pi), 2) * aat / chm[2] * ubsg[2][2] * vbsg[2][2] * h2(y12, y22);

                epsbew = 0.0; //.............................. Check may be there is some gonjamil

                isb = 1;
                if (isb == 0)
                    epsbp = -asf(amsusy) * 2.0 / 3.0 / pi * amuc / glc * (pow(cost, 2) * h2(u1, xx2) + pow(sint, 2) * h2(u2, xx2));
                else if (isb == 1)
                    epsbp = -asf(amsusy) * 2.0 / 3.0 / pi * amuc / glc * (pow(cost, 2) * (h2(u1, xx2) * pow(cbmx, 2) + h2(u1, xx1) * pow(sbmx, 2)) + pow(sint, 2) * (h2(u2, xx2) * pow(cbmx, 2) + h2(u2, xx1) * pow(sbmx, 2)));

                if (isb == 0)
                    epst = -asf(amsusy) * 2.0 / 3.0 / pi * amuc / glc * (pow(cost, 2) * h2(u2, xx1) + pow(sint, 2) * h2(u1, xx1));
                else if (isb == 1)
                    epst = -asf(amsusy) * 2.0 / 3.0 / pi * amuc / glc * (pow(cost, 2) * (h2(u2, xx1) * pow(cbmx, 2) + h2(u2, xx2) * pow(sbmx, 2)) + pow(sint, 2) * (h2(u1, xx1) * pow(cbmx, 2) + h2(u1, xx2) * pow(sbmx, 2)));

                akk = 1 / (1 + (epsb + epsbew) * tanb);
                eta = asf(amsusy) / asf(scw);

                // first redefine the couplings;

                for (int j = 1; j <= 2; j++)
                    for (int k = 1; k <= 2; k++)
                        aacc[j][k] = vbsg[j][1] * tmix[k][1] - vbsg[j][2] * tmix[k][2] * runt(amsusy) / (sq2 * wm * sinb);

                c7imp = 0.0;
                c8imp = 0.0;

                for (int j = 1; j <= 2; j++)
                {
                    // == first we write the improved LO coeff
                    c7imp = c7imp + r23 * pow(vbsg[j][1], 2) * pow((wm / sqk), 2) * ff1(xsqc[j]);
                    c8imp = c8imp + r23 * pow(vbsg[j][1], 2) * pow((wm / sqk), 2) * fg1(xsqc[j]);
                    c7imp = c7imp + akk * accd[j] * vbsg[j][1] * ff3(xsqc[j]);
                    c8imp = c8imp + akk * accd[j] * vbsg[j][1] * fg3(xsqc[j]);
                    for (int k = 1; k <= 2; k++) // k is the stop index
                    {
                        c7imp = c7imp - r23 * pow(aacc[j][k], 2) * pow((wm / str[k]), 2) * ff1(xstc[k][j]);
                        c8imp = c8imp - r23 * pow(aacc[j][k], 2) * pow((wm / str[k]), 2) * fg1(xstc[k][j]);
                        c7imp = c7imp - akk * accd[j] * aacc[j][k] * tmix[k][1] * ff3(xstc[k][j]);
                        c8imp = c8imp - akk * accd[j] * aacc[j][k] * tmix[k][1] * fg3(xstc[k][j]);
                    }
                }

                // ==   First, the LL from the running of the ops
                //        c7ll= -32.d0/3.d0*(c70s-c80s/3.d0)*log(msy/scw)
                //         c8ll= -28.d0/3.d0*c80s*log(msy/scw)
                // == the same but resummed

                c7ll = pow(eta, (16.0 / 21.0)) * c7imp + 8.0 / 3.0 * (pow(eta, (14.0 / 21.0)) - pow(eta, (16.0 / 21.0))) * c8imp;
                c8ll = pow(eta, (14.0 / 21.0)) * c8imp;
                c7sg = tanb * (epsb - epsbp) * akk * ff2(xt) / (asf(amsusy) / 4.0 / pi);
                c8sg = tanb * (epsb - epsbp) * akk * fg2(xt) / (asf(amsusy) / 4.0 / pi);

                c7sh = 8.0 / 3.0 * amuc * tanb / glc * ff2(charged_higgs_ratio) * (-0.50 + pow(cost, 2) * h2(pow((stophc / glc), 2), 0.990) + sint * sint * h2(pow((stoplc / glc), 2), 0.990));
                c8sh = 8.0 / 3.0 * amuc * tanb / glc * fg2(charged_higgs_ratio) * (-0.50 + pow(cost, 2) * h2(pow((stophc / glc), 2), 0.990) + sint * sint * h2(pow((stoplc / glc), 2), 0.990));

                // if you want to have only LO susy coeff
                // if(nlosusy.eq.1)then
                c71s = c7sg; //+ c7ll+c7sh
                c81s = c8sg; //+c8ll+c8sh
                c70 = c70 + c7ll - c70s;
                c80 = c80 + c8ll - c80s;
                c71 = c71 + c71s; //+c71sw+c71sp+c71sh these are only for light stop2
                c81 = c81 + c81s; //+c81sw+c81sp+c81sh
            }
            // switch on ihv
            ee = ee + ees;
        }
    }

    // the ratio R_delta for the B-Bbar mixing and epsilon
    double deltabox = aab(xt); // SM contribution

    if (imod >= 1) // 2HDM contribution
        deltabox = deltabox + pow(bs_au, 4) * charged_higgs_ratio * gboxh(charged_higgs_ratio) / 4.0 + 2 * bs_au * bs_au * xt * (fpbox(xt, xt / charged_higgs_ratio) + gpbox(xt, xt / charged_higgs_ratio) / 4.0);

    if (imod >= 2) // here we include only the light stop
    {
        deltaboxs = 0.0;
        for (int ibox = 1; ibox <= 2; ibox++)
            for (int jbox = 1; jbox <= 2; jbox++)
                deltaboxs = deltaboxs + pow(acc[jbox][2], 2) * pow(acc[ibox][2], 2) * (wm * wm / pow(chm[jbox], 2)) / xt * gpbox(xstc[2][jbox], (pow(chm[ibox], 2) / pow(chm[jbox], 2)));
        deltabox = deltabox + deltaboxs;
    }

    bbox = deltabox / aab(xt);

    *c70l = c70;
    *c71l = c71;
    *c80l = c80;
    *c81l = c81;
    *eel = ee;
    *bboxl = bbox;
}


double gre(double t)
{
    // PARTE REALE DI G(T)
    if (t < 4.0)
        return -2 * pow((atan(sqrt(t / (4 - t)))), 2);

    double pi2 = pi * pi;
    return -pi2 / 2 + 2 * pow((log((sqrt(t) + sqrt(t - 4)) / 2.0)), 2);
}


double gim(double t)
{
    // PARTE IMMAGINARIA DI G(T)
    if (t < 4.0)
        return 0.0;

    return -2 * pi * (log((sqrt(t) + sqrt(t - 4)) / 2.0));
}


double func1(double t)
{
    double z = zfunz;
    return (1 - z * t) * (pow((gre(t) / t + 0.5), 2) + pow((gim(t) / t), 2));
}


double func2(double t)
{
    double z = zfunz;
    return pow((1 - z * t), 2) * (pow((gre(t) / t + 0.5), 2) + pow((gim(t) / t), 2));
}


double func3(double t)
{
    double z = zfunz;
    return gre(t) + t / 2.0;
}


double func4(double t)
{
    double z = zfunz;
    return (1 - z * t) * (gre(t) + t / 2.0);
}


  
//
// ---------------- Beginning of code --------------------------------------------
//       The matching routine calculates the Wilson coefficients for a given model.
//       The bsg routine calculates the branching ratio starting from the
//       Wilson coefficients. Version 1/6/98, bug fixed.
//       Our electroweak corrections are implemented only for mh = 100. (7/2000)

//       Input:
//       as          alpha_s (M_Z)
//       t           top mass [enters only in the calculation of alpha_s(scw)]
//       bc          pole bottom mass - pole charm mass
//       rcb         pole charm mass / pole bottom mass
//       aeinv       1/alpha(muw)
//       scw         matching scale
//       scb         low-energy scale
//       scl         scale for semileptonic
//       vkm         |V_ts V_tb / V_cb |^2
//       bsl         semileptonic BR
//       deltp       cut on photon energy
//       io          LO (io=0) NLO (io=1)
//       c70,c71,c80,
//       c81,ee      matching conditions
//       bbox        ratio box/box_SM for CKM matrix elemts
//       Output:
//       br          BR(b->s gamma)
// ------------------------------------------------------------------------------------------------------

double su_bsg(double as, double t, double bc, double rcb, double aeinv, double scw, double scb, double scl, double vkm, double bsl, double deltp, double io, double c70, double c71, double c80, double c81, double ee, double bbox)
{

    double aa[9], eee[9], ff[9], gg[9], hh[9], clead[9], fnum[9][9], bb[9];
    // PARAMETRI DI INPUT
    wm = 80.419;
    zm1 = 91.187;
    double rbs = 50.0;
    double delt = deltp;
    double hlam = 0.12; // lambda_2 (HQET parameter)
    int ityp = 1;       // calcola f_ij tramite integrali
    // ityp=2      // valori numerici di f_ij per delt=0.99 o 0.9 e sqrt(z)=0.29

    // EW corrections for mh=100 ??
    int iew = 1;

    // ALTRI PARAMETRI
    asc = as;
    ioc = io;
    tc = t;
    double z = rcb * rcb;
    zfunz = z;
    double ae = 1.0 / aeinv;

    double pi2 = pi * pi;

    if (c70 == 0)
        return 0.0;

    // MAGIC NUMBERS
    aa[1] = 14.0 / 23.0;
    aa[2] = 16.0 / 23.0;
    aa[3] = 6.0 / 23.0;
    aa[4] = -12.0 / 23.0;
    aa[5] = 0.4086;
    aa[6] = -0.4230;
    aa[7] = -0.8994;
    aa[8] = 0.1456;
    eee[1] = 4661194.0 / 816831.0;
    eee[2] = -8516.0 / 2217.0;
    eee[3] = 0.0;
    eee[4] = 0.0;
    eee[5] = -1.9043;
    eee[6] = -0.1008;
    eee[7] = 0.1216;
    eee[8] = 0.0183;
    ff[1] = -17.3023;
    ff[2] = 8.5027;
    ff[3] = 4.5508;
    ff[4] = 0.7519;
    ff[5] = 2.0040;
    ff[6] = 0.7476;
    ff[7] = -0.5385;
    ff[8] = 0.0914;
    gg[1] = 14.8088;
    gg[2] = -10.8090;
    gg[3] = -0.8740;
    gg[4] = 0.4218;
    gg[5] = -2.9347;
    gg[6] = 0.3971;
    gg[7] = 0.1600;
    gg[8] = 0.0225;
    hh[1] = 626126.0 / 272277.0;
    hh[2] = -56281.0 / 51730.0;
    hh[3] = -3.0 / 7.0;
    hh[4] = -1.0 / 14.0;
    hh[5] = -0.6494;
    hh[6] = -0.0380;
    hh[7] = -0.0186;
    hh[8] = -0.0057;
    bb[1] = 0.5784;
    bb[2] = -0.3921;
    bb[3] = -0.1429;
    bb[4] = 0.04762;
    bb[5] = -0.1275;
    bb[6] = 0.03174;
    bb[7] = 0.007811;
    bb[8] = -0.003101;
    
    // CALCOLO ALPHA
    double asscw = asf(scw);
    double asscb = asf(scb);
    double eta = asscw / asscb;

    // COEFF WILSON A SCB
    double c10b = -pow(eta, (-12. / 23.)) + pow(eta, (6. / 23.));
    double c20b = (pow(eta, (-12. / 23.)) + 2 * pow(eta, (6. / 23.))) / 3.;
    double sumh = 0.0;

    for (int i = 1; i <= 8; i++)
        sumh = sumh + hh[i] * pow(eta, aa[i]);

    double c70b = pow(eta, (16.0 / 23.0)) * c70 + 8. / 3. * (pow(eta, (14. / 23.)) - pow(eta, (16. / 23.))) * c80 + sumh;

    int iwrongsign = 0;
    if (c70b < 0.0)
        iwrongsign = 0; // Sign as in SM
    else
        iwrongsign = 1; // Sign has been flipped: trouble w/ b --> sll!

    // addition of sign of C7 = sign of SM constraint (equiv b->s l+l- sign):
    // electroweak corrections only for the calculation of c70b
    double c70t, c80t, c70bew;
    if (iew == 1)
    {
        c70t = c70 * (0.974); //-0.005d0)
        c80t = c80 * (0.993); // -0.005d0)
                              //   c70(mb) including ew corrections; last term from ew from mixings
        c70bew = pow(eta, (16. / 23.)) * c70t + 8. / 3. * (pow(eta, (14.0 / 23.0)) - pow(eta, (16. / 23.))) * c80t + sumh + 0.00054;
    }
    else
        c70bew = c70b;

    double c80b = (c80 + 313063.0 / 363036.0) * pow(eta, (14.0 / 23.0)) - 0.9135 * pow(eta, 0.4086) + 0.0873 * pow(eta, (-0.4230)) - 0.0571 * pow(eta, (-0.8994)) + 0.0209 * pow(eta, 0.1456);
    double sumg, c71b;
    if (io == 1)
    {
        sumg = 0.0;
        for (int i = 1; i <= 8; i++)
        {
            // old     sumg=sumg+(eee(i)*eta*ee+
            //     +   ff(i)+gg(i)*eta)*eta**aa(i)
            sumg = sumg + (eee[i] * eta * (ee + 4.0 / 3.0 * log(scw / wm)) + ff[i] + (gg[i] + 12 * bb[i] * log(scw / wm)) * eta) * pow(eta, aa[i]);
        }
        c71b = pow(eta, (39. / 23)) * c71 + 8. / 3 * (pow(eta, (37. / 23)) - pow(eta, (39. / 23))) * c81;
        c71b = c71b + (297664. / 14283. * pow(eta, (16. / 23.)) - 7164416. / 357075. * pow(eta, (14. / 23.)) + 256868. / 14283. * pow(eta, (37. / 23.)) - 6698884. / 357075. * pow(eta, (39. / 23.))) * c80;
        c71b = c71b + 37208. / 4761. * (pow(eta, (39. / 23.)) - pow(eta, (16. / 23.))) * c70 + sumg;
    }
    clead[1] = c10b;
    clead[2] = c20b;
    clead[3] = -pow(eta, (-12.0 / 23.0)) / 27. + 2 * pow(eta, (6. / 23.)) / 63. - 0.0659 * pow(eta, 0.4086) + 0.0595 * pow(eta, (-0.423)) - 0.0218 * pow(eta, (-0.8994)) + 0.0335 * pow(eta, 0.1456);
    clead[4] = -pow(eta, (-12.0 / 23.0)) / 9. + pow(eta, (6. / 23.)) / 21. + 0.0237 * pow(eta, 0.4086) - 0.0173 * pow(eta, (-0.423)) - 0.1336 * pow(eta, (-0.8994)) - 0.0316 * pow(eta, 0.1456);
    clead[5] = pow(eta, (-12.0 / 23.0)) / 108. - pow(eta, (6. / 23.)) / 126. + 0.0094 * pow(eta, 0.4086) - 0.01 * pow(eta, (-0.423)) + 0.0010 * pow(eta, (-0.8994)) - 0.0017 * pow(eta, 0.1456);
    clead[6] = -pow(eta, (-12.0 / 23.0)) / 36. - pow(eta, (6. / 23.)) / 84. + 0.0108 * pow(eta, 0.4086) + 0.0163 * pow(eta, (-0.423)) + 0.0103 * pow(eta, (-0.8994)) + 0.0023 * pow(eta, 0.1456);
    clead[7] = c70b;
    clead[8] = c80b;

    // CORREZIONI HQET
    double bm2 = pow((bc / (1 - sqrt(z))), 2);
    double bm = sqrt(bm2); // bottom quark mass
    double cm2 = z * bm2;  // charm squared mass
    double fkin = 1 - 8 * z + 8 * pow(z, 3) - pow(z, 4) - 12 * pow(z, 2) * log(z);
    double hqb = -6 * hlam * (1 - pow((1 - z), 4) / fkin);
    double hqc = hlam * (c10b / 54.0 - c20b / 9.0) / c70b; // corrected according to NPB version
    double hqet = 1 + hqb / bm2 + hqc / cm2;

    // CALCOLO LEADING
    // vkm from input is the result of a SM fit here we change to other models
    double box = 1.0 + (1.04884 - vkm) * (1.0 - 1.0 / sqrt(bbox)) / vkm;
    // box=1.d0   !in case we don't want that
    double deltg, cb, csl;
    double cd = 0.0;
    // Czarnecki-Marciano QED correction
    double alpha0 = 1.0 / 137.036;
    double cqed0 = alpha0 / ae * (1 - 2.0 * ae * log(zm1 / bm) / pi) * (1 - ae / pi * (104.0 / 243.0 - 8.0 * c70 / 9.0) * log(wm / bm) / fabs(c70b));
    double delt2, delt3, deltg1, fff77, fff88, fff78, eps, est0, est1, fff22, fff27, est2;
    double br = bsl * vkm * 6 * ae * pow(c70b, 2) / (pi * fkin) * hqet * box;

    if (io == 0)
    {
        br = br * cqed0;
        return br;
    }

    // CORREZIONE NLO
    if (io == 1)
    {
        cb = -8. * asf(scb) / (3 * pi); 
        // dalla massa polo del b

        double z2 = z * z;
        double z3 = z2 * z;
        double z4 = z3 * z;
        double zs = sqrt(z);
        double zl = log(z);
        // **** ho portato 17./ nella riga sotto
        double hz = -(1 - z2) * (25. / 4. - 239. / 3. * z + 25. / 4. * z2) + z * zl * (20 + 90 * z - 4. / 3. * z2 + 17. / 3. * z3) + z2 * pow(zl, 2) * (36 + z2) + (1 - z2) * (17 - 64 * z + 17 * z2) / 3. * log(1 - z);
        hz = hz - 4 * (1 + 30 * z2 + z4) * zl * log(1 - z) - (1 + 16 * z2 + z4) * (6 * sp(z) - pi2) - 32 * zs * zs * zs * (1 + z) * (pi2 - 4 * sp(zs) + 4 * sp(-zs) - 2 * zl * log((1 - zs) / (1 + zs)));
        csl = 2 * asf(scl) / (3 * pi) * hz / fkin; // dal semileptonico

        double rie3 = 1.202057;
        double r2 = -833 + 144 * pi2 * pow(zs, 3) + (1728 - 180 * pi2 - 1296 * rie3 + (1296 - 324 * pi2) * zl + 108 * pow(zl, 2) + 36 * pow(zl, 3)) * z + (648 + 72 * pi2 + (432 - 216 * pi2) * zl + 36 * pow(zl, 3)) * z2;
        r2 = 2. / 243. * (r2 + (-54 - 84 * pi2 + 1092 * zl - 756 * pow(zl, 2)) * z3);
        double r1 = -r2 / 6.;
        double r7 = -10. / 3. - 8 * pi2 / 9.;
        double r8 = -4. / 27. * (-33 + 2 * pi2);
        double geff1 = -208.0 / 243.0;
        double geff2 = 416.0 / 81.0;
        double geff7 = 32.0 / 3.0;
        double geff8 = -32.0 / 9.0;
        cd = c10b * (r1 + geff1 * log(bm / scb)) + c20b * (r2 + geff2 * log(bm / scb));
        cd = cd + c70b * (r7 + geff7 * log(bm / scb)) + c80b * (r8 + geff8 * log(bm / scb));
        cd = 2.0 * asscb / (4 * pi) * c70b * (c71b + cd); // dall'ampiezza D

        deltg = log(delt);

        if (ityp == 1)
        {
            delt2 = delt * delt;
            delt3 = delt2 * delt;
            deltg1 = log(1 - delt);
            fff77 = (10 * delt + delt2 - 2. / 3. * delt3 + delt * (delt - 4) * deltg) / 3.0;
            //      old formula
            //      fff88=-2*log(rbs)*(delt2+2*delt+2*deltg1)+2*sp(1-delt)-pi2/3.
            //      fff88=(fff88-delt*(1+2*delt)*deltg+8*deltg1-2./3.*delt3+3*delt2
            //     +   +7*delt)/27.
            //      fff78=8./9.*(sp(1-delt)-pi2/6.-delt*deltg+(11*delt-3*delt2+
            //     +   delt3/3.)/4.)
            //      new and correct formula
            fff88 = -2 * log(rbs) * (delt2 + 2 * delt + 4 * deltg1) + 4 * sp(1 - delt) - 2 * pi2 / 3.0;
            fff88 = (fff88 - delt * (2 + delt) * deltg + 8 * deltg1 - 2. / 3. * delt3 + 3 * delt2 + 7 * delt) / 27.0;
            fff78 = 8. / 9. * (sp(1 - delt) - pi2 / 6. - delt * deltg + (9 * delt - delt2 + delt3 / 3.) / 4.);
            eps = 1.0e-4;
            est0 = 0.0;
            est1 = (1 - delt) / z;
            est2 = 1. / z;
            printf("\n\n %e %e %e", est0, est1, eps); // exit(1);
            fff22 = 16 * z / 27. * (delt * gauss1(func1, est0, est1, eps) + gauss1(func2, est1, est2, eps));
            fff27 = -8 * z2 / 9. * (delt * gauss1(func3, est0, est1, eps) + gauss1(func4, est1, est2, eps));
        }

        else if (ityp == 2)
        {
            if (fabs(delt - 0.99) < 0.0001)
            {
                fff77 = 3.42106099217725;
                // old numbers
                //   fff78=0.394065893946580
                //   fff88=0.668299012321822
                // new numbers (correct) for delta=0.99
                fff78 = 0.389665893956536;
                fff88 = 3.216166804631025;
                fff22 = 3.402419197348582e-002;
                fff27 = 1.817503700368764e-002;
            }
            else if (fabs(delt - 0.9) < 0.0001)
            {
                fff77 = 3.20598527956;
                fff78 = 0.38734061186;
                fff88 = 1.31742266135;
                fff22 = 3.40367951120922e-002;
                fff27 = 1.81788563733362e-002;
            }
        }

        double fff28 = -fff27 / 3.;
        double fff11 = fff22 / 36.;
        double fff12 = -fff22 / 3.;
        double fff17 = -fff27 / 6.;
        double fff18 = -fff28 / 6.;
        fnum[1][1] = fff11;
        fnum[1][2] = fff12;
        fnum[1][3] = -0.003493067823644294;
        fnum[1][4] = 0.0005821779706073824;
        fnum[1][5] = -0.04589256102467917;
        fnum[1][6] = -0.05997538991269699;
        fnum[1][7] = fff17;
        fnum[1][8] = fff18;
        fnum[2][2] = fff22;
        fnum[2][3] = 0.02095840694186576;
        fnum[2][4] = -0.003493067823644294;
        fnum[2][5] = 0.2753553661480751;
        fnum[2][6] = 0.359852339476182;
        fnum[2][7] = fff27;
        fnum[2][8] = fff28;
        fnum[3][3] = 0.01399990588537613;
        fnum[3][4] = -0.004666635295125378;
        fnum[3][5] = 0.3276651145509532;
        fnum[3][6] = 0.06660649932577872;
        fnum[3][7] = 0.04208256917382194;
        fnum[3][8] = -0.01402752305794064;
        fnum[4][4] = 0.008791470008620995;
        fnum[4][5] = -0.05461085242515887;
        fnum[4][6] = 0.1569505914595811;
        fnum[4][7] = -0.007013761528970321;
        fnum[4][8] = 0.002337920509656775;
        fnum[5][5] = 1.93694064002221;
        fnum[5][6] = 0.9505876392301583;
        fnum[5][7] = 0.5925919999999998;
        fnum[5][8] = -0.1975306666666666;
        fnum[6][6] = 0.9305162079553912;
        fnum[6][7] = 0.0001919555740097084;
        fnum[6][8] = -0.00006398519133657409;
        fnum[7][7] = fff77;
        fnum[7][8] = fff78;
        fnum[8][8] = fff88;
    }

    double a1 = (exp(-asscb * deltg * (7 + 2 * deltg) / (3 * pi)) - 1) * pow(c70b, 2);
    double a2 = 0.0;

    for (int j = 1; j <= 8; j++)
        for (int i = 1; i <= j; i++)
            a2 = a2 + fnum[i][j] * clead[i] * clead[j];

    a2 = asscb / pi * a2;
    double ca = a1 + a2; // dal bremsstrahlung

    // QED correction after eq 11 of Kagan-Neubert
    double c7em = (32.0 / 75.0 * pow(eta, (-9.0 / 23.0)) - 40.0 / 69.0 * pow(eta, (-7.0 / 23.0)) + 88. / 575. * pow(eta, (16.0 / 23.0))) * c70 + (-32. / 575. * pow(eta, (-9.0 / 23.0)) + 32. / 1449. * pow(eta, (-7.0 / 23.0)) + 640. / 1449. * pow(eta, (14.0 / 23.0)) - 704. / 1725. * pow(eta, (16.0 / 23.0))) * c80 + -190. / 8073. * pow(eta, (-35.0 / 23.0)) - 359. / 3105. * pow(eta, (-17. / 23.)) + 4276. / 121095. * pow(eta, (-12. / 23.)) + 350531. / 1009125. * pow(eta, (-9. / 23.)) + 2. / 4347. * pow(eta, (-7. / 23.)) - 5956 / 15525. * pow(eta, (6. / 23.)) + 38380. / 169533. * pow(eta, (14. / 23.)) - 748. / 8625. * pow(eta, (16. / 23.));

    // here we can decide where to put the QED correction: using cqed or in the
    // overall QED factor qed1 below
    double cqed = 2.0 * ae / asscb * c7em * c70b;
    //       TRUNCATED VERSION
    //       deff=sqrt(abs((1+cb+csl+(cd+ca+cqed)/c70bew**2)*c70bew**2))
    //        NB here the term |D|**2 in eq.16 was expanded in powers of alphas
    //        this may cause problems when c70b is small therefore here we put
    //        also the option without truncation
    //       NON TRUNCATED VERSION

    double deff = sqrt(fabs(pow((c70bew + cd / 2.0 / c70b), 2) + ca + cqed + (cb + csl) * pow(c70b, 2)));

    // - for the same reason we need to recalculate hqc
    hqc = hlam * (c10b / 54.0 - c20b / 9.0) * c70b / pow(deff, 2); // corrected according to NPB version
    double hqetnlo = 1 + hqb / bm2 + hqc / cm2;

    br = br * pow(deff, 2) / pow(c70b, 2) * hqetnlo / hqet;

    // semileptonic qed corr
    double cqed1 = (1 - 2.0 * ae * log(zm1 / bm) / pi);

    br = br * alpha0 / ae * cqed1;
    return br;
}
