#include <math.h>
#include <stdio.h>
#include <string.h>

#include "gaugino.h"
#include "variables.h"

int main(int argc, char *argv[])
{
    if (argc != 2)
        return 2;

    double mu = 200.0;
    if (strcmp(argv[1], "nan") == 0)
        mu = NAN;
    else if (strcmp(argv[1], "inf") == 0)
        mu = INFINITY;
    else if (strcmp(argv[1], "finite") != 0)
        return 2;

    g1ewsb = 0.36;
    g2ewsb = 0.65;
    mz = 91.1876;
    mw = 80.379;
    pizzp = 0.0;
    irge = 1;
    irgmax = 2;
    inorc = 0;

    double mc[3] = {};
    double mn[5] = {};
    double xmn[5] = {};
    su_gaugino(mu, 100.0, 150.0, 1000.0, 1.0, 0.2, mc, mn, xmn);

    if (strcmp(argv[1], "finite") != 0) {
        fprintf(stderr, "Non-finite neutralino masses were not rejected.\n");
        return 1;
    }

    for (int i = 1; i <= 4; ++i) {
        if (!isfinite(mn[i]) || !isfinite(xmn[i]))
            return 1;
    }
    return 0;
}
