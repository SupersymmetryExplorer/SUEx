#include <stdio.h>
#include <math.h>
#include "fermion_corrections.h"
#include "variables.h"
#include "loop_integrals.h"
#include "numericx.h"
#include "qcd_running.h"



//
//	Calculates the radiative corrections to the top quark mass including the standard and susy qcd corrections
//	(the standard corrections are also calculable with runm) and the electroweak corrections including the
// contributions of gauge bosons, higgs bosons, Charginos and Neutralinos.
//
// The input are respectively: the strong coupling constant, the pole masses, running masses and yukawa couplings
//			of the top and bottom quarks, tan(beta), the 3d generation squark mass terms and trilinear couplings and mu.
//
// Returns the radiative correction to the top quark mass.
//-------------------------------------------------------------------------------------------------------------------------------------

double su_topmscr(double alphas, double mt, double mb, double rmt, double yt, double yb, double tbeta, double mgl)
{
    // MZ sfermion state; masses and angles use the same convention.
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
    // Basic parameters and definitions used
    //-----------------------------------------------------------------------------------------------------------------------------------

    //	tbeta = beta;
    double sw = sqrt(sw2);
    double cw = sqrt(1.0 - sw2);
    double g2 = sqrt(g22);
    double e = g2 * sw;
    double cbeta2 = 1.0 / (1.0 + pow(tbeta, 2));
    double cbet = sqrt(cbeta2);
    double sbet = sqrt(1.0 - cbeta2);

    double sa = sin(running_alfa);
    double ca = cos(running_alfa);

    //
    // fix ren. scale (used in b0, b1): mz here.
    //----------------------------------------------------------------------------------------------------------------------------------

    double scalsave = scale;
    scale = mz;
    double ct = cos(thet);
    double st = sin(thet);
    double cb = cos(theb);
    double sb = sin(theb);

    //
    // defining couplings:
    //-----------------------------------------------------------------------------------------------------------------------------------

    double gtl = .50 - (2.0 / 3) * pow(sw, 2);
    double gtr = (2.0 / 3) * pow(sw, 2);

    //
    // Various contributions:
    //-----------------------------------------------------------------------------------------------------------------------------------


    //
    // 1st and 2nd line of D18 (https://arxiv.org/pdf/hep-ph/9606211). A quantity of (5+ 3ln(m/Q) is missing which is added later in this routine)
    // ------------------------------------------------------------------------------------------

    double temp = 0.0;
    temp += creal(su_b1(pow(mt, 2), mgl, mst1)) + creal(su_b1(pow(mt, 2), mgl, mst2));
    temp += -mgl / mt * sin(2 * thet) * (creal(su_b0(pow(mt, 2), mgl, mst1)) - creal(su_b0(pow(mt, 2), mgl, mst2)));
    double dqcd = 16 * pi * alphas / 3 * temp;

    //
    // Mgluino/mt*sin(2*thet)*
    //-----------------------------------------------------------------------------------------------------------------------------------

    //
    // 3rd and 4th line of D18 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------


    temp = 0.0;
    temp += pow(sa, 2) * (creal(su_b1(pow(mt, 2), rmt, running_mh)) + creal(su_b0(pow(mt, 2), rmt, running_mh)));
    temp += +pow(ca, 2) * (creal(su_b1(pow(mt, 2), rmt, running_ml)) + creal(su_b0(pow(mt, 2), rmt, running_ml)));
    temp += +pow(cbet, 2) * (creal(su_b1(pow(mt, 2), rmt, running_ma)) - creal(su_b0(pow(mt, 2), rmt, running_ma)));
    temp += +pow(sbet, 2) * (creal(su_b1(pow(mt, 2), rmt, mz)) - creal(su_b0(pow(mt, 2), rmt, mz)));
    double dyuk = pow(yt, 2) / 2 * temp;


    //
    // 5th line and first part of 6th line of D18 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------

    temp = 0.0;
    temp += (pow(yb, 2) * pow(sbet, 2) + pow(yt, 2) * pow(cbet, 2)) * creal(su_b1(pow(mt, 2), mb, running_mch));
    temp += (pow(g2, 2) + pow(yb, 2) * pow(cbet, 2) + pow(yt, 2) * pow(sbet, 2)) * creal(su_b1(pow(mt, 2), mb, mw));
    dyuk += +.5 * temp;
    dyuk += +pow(yb, 2) * pow(cbet, 2) * (creal(su_b0(pow(mt, 2), mb, running_mch)) - creal(su_b0(pow(mt, 2), mb, mw)));


    //
    // Second part of 6th line and 7th line of D18 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------

    double dgauge = -pow(e, 2) * pow((2.0 / 3), 2) * (5.0 + 3 * log(pow(mz, 2) / pow(mt, 2)));
    dgauge += +pow(g2, 2) / pow(cw, 2) * ((pow(gtl, 2) + pow(gtr, 2)) * creal(su_b1(pow(mt, 2), mt, mz)) + 4 * gtl * gtr * creal(su_b0(pow(mt, 2), mt, mz)));


    double sq2 = sqrt(2.0);
    double ytr = -4.0 / 3;
    double ytl = 1.0 / 3;

    double ap1tl = 0.0;
    double bp1tl = e / cw / sq2 * ytl;
    double ap1tr = e / cw / sq2 * ytr;
    double bp1tr = 0.0;
    double ap2tl = 0.0;
    double bp2tl = sq2 * g2 * (0.50);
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


    double antr[5], bntr[5], antl[5], bntl[5];
    double ant1[5], bnt1[5], ant2[5], bnt2[5];

    for (int i = 1; i <= 4; i++)
    {
        antr[i] = z[i][1] * ap1tr + z[i][2] * ap2tr + z[i][3] * ap3tr + z[i][4] * ap4tr;
        bntr[i] = z[i][1] * bp1tr + z[i][2] * bp2tr + z[i][3] * bp3tr + z[i][4] * bp4tr;
        antl[i] = z[i][1] * ap1tl + z[i][2] * ap2tl + z[i][3] * ap3tl + z[i][4] * ap4tl;
        bntl[i] = z[i][1] * bp1tl + z[i][2] * bp2tl + z[i][3] * bp3tl + z[i][4] * bp4tl;
    }

    for (int i = 1; i <= 4; i++)
    {
        ant1[i] = ct * antl[i] + st * antr[i];
        bnt1[i] = ct * bntl[i] + st * bntr[i];
        ant2[i] = -st * antl[i] + ct * antr[i];
        bnt2[i] = -st * bntl[i] + ct * bntr[i];
    }

    double ax1tbl = 0.0;
    double bx1tbl = g2;
    double ax1tbr = 0.0;
    double bx1tbr = 0.0;
    double ax2tbl = -yt;
    double bx2tbl = 0.0;
    double ax2tbr = 0.0;
    double bx2tbr = -yb;

    double actbl[3], actbr[3], bctbl[3], bctbr[3];
    double actb1[3], actb2[3], bctb1[3], bctb2[3];
    for (int i = 1; i <= 2; i++)
    {
        actbl[i] = v[i][1] * ax1tbl + v[i][2] * ax2tbl;
        bctbl[i] = u[i][1] * bx1tbl + u[i][2] * bx2tbl;
        actbr[i] = v[i][1] * ax1tbr + v[i][2] * ax2tbr;
        bctbr[i] = u[i][1] * bx1tbr + u[i][2] * bx2tbr;
    }

    for (int i = 1; i <= 2; i++)
    {
        actb1[i] = cb * actbl[i] + sb * actbr[i];
        bctb1[i] = cb * bctbl[i] + sb * bctbr[i];
        actb2[i] = -sb * actbl[i] + cb * actbr[i];
        bctb2[i] = -sb * bctbl[i] + cb * bctbr[i];
    }

    //
    // Second last line of D18 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------
        
    double dnino = 0.0;
    for (int i = 1; i <= 4; i++)
    {
        dnino = dnino + .5 * ((pow(ant1[i], 2) + pow(bnt1[i], 2)) * creal(su_b1(pow(mt, 2), dxmn[i], mst1)) + 2 * ant1[i] * bnt1[i] * dxmn[i] / mt * creal(su_b0(pow(mt, 2), dxmn[i], mst1)));
        dnino = dnino + .5 * ((pow(ant2[i], 2) + pow(bnt2[i], 2)) * creal(su_b1(pow(mt, 2), dxmn[i], mst2)) + 2 * ant2[i] * bnt2[i] * dxmn[i] / mt * creal(su_b0(pow(mt, 2), dxmn[i], mst2)));
    }


    //
    // Last line of D18 (https://arxiv.org/pdf/hep-ph/9606211)
    // ------------------------------------------------------------------------------------------

    double mc[3];
    mc[1] = dmc1;
    mc[2] = dmc2;
    double dcino = 0.0;
    for (int i = 1; i <= 2; i++)
    {
        dcino = dcino + .5 * ((pow(actb1[i], 2) + pow(bctb1[i], 2)) * creal(su_b1(pow(mt, 2), mc[i], msb1)) + 2 * actb1[i] * bctb1[i] * mc[i] / mt * creal(su_b0(pow(mt, 2), mc[i], msb1)));
        dcino = dcino + .5 * ((pow(actb2[i], 2) + pow(bctb2[i], 2)) * creal(su_b1(pow(mt, 2), mc[i], msb2)) + 2 * actb2[i] * bctb2[i] * mc[i] / mt * creal(su_b0(pow(mt, 2), mc[i], msb2)));
    }


    //
    // Pure QCD correction (including logs):
    //-----------------------------------------------------------------------------------------------------------------------------------

    double mtlog = log(pow((rmt / mz), 2));
    double delmt = alphas / pi * (5.0 / 3 - mtlog) + pow(alphas, 2) * (0.5380 - 0.1815 * mtlog + 0.038 * pow(mtlog, 2));

    //
    // SUSY contributions added:
    //-----------------------------------------------------------------------------------------------------------------------------------

    double delmtop = -delmt + (dqcd + dyuk + dgauge + dnino + dcino) / (16 * pow(pi, 2));
    scale = scalsave;
    return delmtop;

}


//
// Eq 16 from (https://arxiv.org/pdf/hep-ph/9606211)
// --------------------------------------------------------------------------
// -d Re B0(s,a,b)/da above the two-particle threshold.
static long double tau_b0_open_derivative(long double s,
                                           long double a,
                                           long double b)
{
    if (b == 0.0L)
        return (logl(a) - logl(s - a)) / s;

    const long double ra = sqrtl(a);
    const long double rb = sqrtl(b);
    const long double root = sqrtl(
        (s - (ra + rb) * (ra + rb)) *
        (s - (ra - rb) * (ra - rb)));
    const long double abroot = ra * rb;
    const long double y = root / (2.0L * abroot);
    const long double ratio = (y == 0.0L) ? 1.0L : asinhl(y) / y;
    const long double integral = -ratio / abroot;

    return (logl(a) - logl(b) - (a - b - s) * integral)
         / (2.0L * s);
}


// Average the analytic derivative between the two squared masses.
// Caller must verify that BOTH mass pairs lie above the threshold in s.
static double tau_b0_open_difference(double s, double mu,
                                      double m2, double msn)
{
    const long double a = (long double)m2 * m2;
    const long double c = (long double)mu * mu;
    const long double b = (long double)msn * msn;
    const long double midpoint = (a + c) / 2.0L;
    const long double halfwidth = (c - a) / 2.0L;
    const long double nodes[4] = {
        0.18343464249564980494L, 0.52553240991632898582L,
        0.79666647741362673959L, 0.96028985649753623168L
    };
    const long double weights[4] = {
        0.36268378337836198297L, 0.31370664587788728734L,
        0.22238103445337447054L, 0.10122853629037625915L
    };
    long double sum = 0.0L;
    for (int i = 0; i < 4; ++i) {
        const long double offset = halfwidth * nodes[i];
        sum += weights[i] * (
            tau_b0_open_derivative(s, midpoint - offset, b) +
            tau_b0_open_derivative(s, midpoint + offset, b));
    }
    return (double)(sum / 2.0L);
}


// Stable below-threshold B0 divided difference, including equal squared masses.
static double tau_b0_difference(double p2, double mu,
                                double m2, double msn)
{
    const double mass_scale =
        fmax(fmax(mu * mu, m2 * m2), fmax(msn * msn, p2));
    const double a = m2 * m2 / mass_scale;
    const double c = msn * msn / mass_scale;
    const double p = p2 / mass_scale;
    const double delta = (mu - m2) * (mu + m2) / mass_scale;

    auto integrand = [&](double t) {
        // Removable endpoint when the sneutrino mass is zero.
        if (t == 0.0 && c == 0.0)
            return 1.0 / (a - p);

        const double denominator =
            t * a + (1.0 - t) * c - t * (1.0 - t) * p;
        const double z = t * delta / denominator;
        const double ratio = (z == 0.0) ? 1.0 : log1p(z) / z;
        return t / denominator * ratio;
    };

    auto integrate = [&](auto&& self,
                         double left, double right,
                         double fl, double fm, double fr,
                         double whole, double tolerance,
                         int depth) -> double {
        const double middle = 0.5 * (left + right);
        const double flm = integrand(0.5 * (left + middle));
        const double frm = integrand(0.5 * (middle + right));
        const double first =
            (middle - left) * (fl + 4.0 * flm + fm) / 6.0;
        const double second =
            (right - middle) * (fm + 4.0 * frm + fr) / 6.0;
        const double difference = first + second - whole;

        if (fabs(difference) <= 15.0 * tolerance)
            return first + second + difference / 15.0;
        if (depth == 0)
            return NAN;

        return self(self, left, middle, fl, flm, fm,
                    first, tolerance / 2.0, depth - 1)
             + self(self, middle, right, fm, frm, fr,
                    second, tolerance / 2.0, depth - 1);
    };

    const double fl = integrand(0.0);
    const double fm = integrand(0.5);
    const double fr = integrand(1.0);
    const double whole = (fl + 4.0 * fm + fr) / 6.0;
    const double tolerance = 1.0e-12;

    return integrate(integrate, 0.0, 1.0,
                     fl, fm, fr, whole, tolerance, 32) / mass_scale;
}


double su_taumscr(double tgbeta, double mu, double m2, double mnstau)
{
    const double scalsave = scale;
    scale = mz;
    const double mtau = 1.7771;
    const double p2 = mtau * mtau;
    const double mu2 = mu * mu;
    const double m22 = m2 * m2;
    const double difference = (mu - m2) * (mu + m2);
    pi = 4.0 * atan(1.0);

    if (mu == 0.0 || m2 == 0.0) {
        scale = scalsave;
        return 0.0;
    }

    const bool nearly_equal =
        fabs(difference) < 1.0e-3 * fmax(mu2, m22);
    const bool below_thresholds =
        mtau < fabs(mu) + fabs(mnstau) &&
        mtau < fabs(m2) + fabs(mnstau);
    const bool above_thresholds =
        mtau > fabs(mu) + fabs(mnstau) &&
        mtau > fabs(m2) + fabs(mnstau);

    double loop_difference;
    if (nearly_equal && below_thresholds) {
        loop_difference = tau_b0_difference(p2, mu, m2, mnstau);
    } else if (nearly_equal && above_thresholds) {
        loop_difference = tau_b0_open_difference(p2, mu, m2, mnstau);
    } else {
        loop_difference =
            (creal(su_b0(p2, m2, mnstau))
           - creal(su_b0(p2, mu, mnstau))) / difference;
    }

    const double correction =
        g22 / (16.0 * pi * pi) * mu * m2 * tgbeta * loop_difference;
    scale = scalsave;
    return correction;
}



//
// Calculates the SUSY radiative corrections to the bottom mass including the susy QCD corrections (the standard ones are
//	calculated with runm) and the dominant electroweak corrections due to the yukawa couplings.
//
// The input are respectively:
//		The strong coupling constant, pole b mass,
// 	The running top and bottom masses, the top yukawa coupling, tan(beta),
// The su[2] gaugino mass, the gluino mass, the 3d generation squark mass  terms, the 3d generation trilinear couplings
//	and the parameter mu.
// Returns the SUSY radiative correction to the bottom mass.
// These corrections are then re-summed in the main routine.
//-------------------------------------------------------------------------------------------------------------------------------------

//
//	Referance:
//	 Precision corrections in the minimal supersymmetric standard model
//	 D.M.Pierce, J.A.Bagger, K.T.Matchev and R.J.Zhang
//  arXiv:hep-ph/9606211
//-------------------------------------------------------------------------------------------------------------------------------------

static double b11(double x)
{
    return .5 * (.5 + 1.0 / (1.0 - x) + log(x) / pow((1.0 - x), 2));
}


static double b12(double x)
{
    return .5 * (.5 + 1.0 / (1.0 - x) + log(x) / pow((1.0 - x), 2) - log(x));
}


double su_bmsusycr(double alphas, double mb, double rmt, double rmb, double yt, double tbeta, double m2, double mgluino, double mu)
{
    // MZ sfermion state; masses and angles use the same convention.
    const double msb1 = msb1sfbp;
    const double msb2 = msb2sfbp;
    const double mst1 = mst1sfbp;
    const double mst2 = mst2sfbp;
    const double thet = thetsfbp;
    const double theb = thebsfbp;


    double scalsave = scale;
    scale = mz;

    double ct2 = pow(cos(thet), 2);
    double st2 = pow(sin(thet), 2);
    double x1 = pow((msb1 / mgluino), 2);
    double x2 = pow((msb2 / mgluino), 2);
    double mm1 = (msb1> mgluino) ? msb1: mgluino;
    double mm2 = (msb2> mgluino) ?msb2: mgluino;
    double r1, r2;

    if (x1 >= 1.0)
        r1 = b11(x1) - log(pow(mm1, 2) / pow(scale, 2)) / 2;
    else
        r1 = b12(x1) - log(pow(mm1, 2) / pow(scale, 2)) / 2;

    if (x2 >= 1.0)
        r2 = b11(x2) - log(pow(mm2, 2) / pow(scale, 2)) / 2;
    else
        r2 = b12(x2) - log(pow(mm2, 2) / pow(scale, 2)) / 2;

    double ginosq = -alphas / pi / 3 * (r1 + r2 - mgluino / rmb * sin(2 * theb) * (creal(su_b0(pow(mb, 2), mgluino, msb1)) - creal(su_b0(pow(mb, 2), mgluino, msb2))));

    double temp = 1.0;
    temp *= -g22 / 16 / pow(pi, 2) * mu * m2 * tbeta / (pow(mu, 2) - pow(m2, 2));
    temp *= (ct2 * creal(su_b0(pow(mb, 2), m2, mst1)) + st2 * creal(su_b0(pow(mb, 2), m2, mst2)) - ct2 * creal(su_b0(pow(mb, 2), mu, mst1)) - st2 * creal(su_b0(pow(mb, 2), mu, mst2)));

    double cinost = -pow(yt, 2) / pow(pi, 2) / 16 * mu * tbeta / 2.0 * sin(2 * thet) / rmt * (creal(su_b0(pow(mb, 2), mu, mst1)) - creal(su_b0(pow(mb, 2), mu, mst2))) + temp;

    double delmb = ginosq + cinost;
    scale = scalsave;
    return delmb;
}



