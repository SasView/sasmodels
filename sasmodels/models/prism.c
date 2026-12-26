static double
form_volume(double n_sides, double radius_average, double length)
{
    // radius_average is the radius of the disc with the same area as the polygon.
    return M_PI*square(radius_average)*length;
}

// Squared modulus of the 2D form factor of a regular polygon with n sides, for an
// in-plane scattering vector of length qab.
//
// The sum runs over the edges. The normal to edge j is at an angle alpha_j to the
// a axis, with one vertex of the polygon on that axis, so alpha_j = (2j+1) pi/n.
// With C = cos(phi - alpha_j) and S = sin(phi - alpha_j), the terms in Wuttke's
// expression become
//      q.M_j         = qab * apothem * C
//      q.E_j         = qab * half_edge * S     (up to a sign, and sinc is even)
//      n.(q x E_j)   = qab * half_edge * C
//
// C and S for the first edge are given. The next edges are found by rotating by
// 2 pi/n, which avoids a trig call for each edge.
static double
polygon_Fsq(double qab, double C, double S, double cos_step, double sin_step,
    int n, double half_edge, double apothem)
{
    // Opposite edges of a polygon with an even number of sides give the same real
    // part and cancelling imaginary parts, so only half of them are needed.
    const int is_even = (n%2 == 0);
    const int n_edges = is_even ? n/2 : n;

    if (qab == 0.0) {
        return square(n*half_edge*apothem);  // area squared
    }

    double re = 0.0;
    double im = 0.0;
    for (int j=0; j < n_edges; j++) {
        double sin_qM, cos_qM;
        SINCOS(qab*apothem*C, sin_qM, cos_qM);
        const double term = C*sas_sinx_x(qab*half_edge*S);
        re += term*sin_qM;
        im += term*cos_qM;

        // cos(x - step), sin(x - step)
        const double next_C = C*cos_step + S*sin_step;
        S = S*cos_step - C*sin_step;
        C = next_C;
    }
    const double scale = 2.0*half_edge/qab;
    return is_even ? square(2.0*scale*re) : square(scale)*(re*re + im*im);
}

static double
Iq(double q,
    double sld,
    double sld_solvent,
    double n_sides,
    double radius_average,
    double length)
{
    const int n = (int)n_sides;
    const double circumradius = radius_average/sqrt(sas_sinx_x(2.0*M_PI/n));
    double sin_half, cos_half;  // half of the angle between neighbouring edges
    SINCOS(M_PI/n, sin_half, cos_half);
    const double half_edge = circumradius*sin_half;
    const double apothem = circumradius*cos_half;
    const double cos_step = cos_half*cos_half - sin_half*sin_half;
    const double sin_step = 2.0*sin_half*cos_half;

    // |F|^2 is unchanged by a rotation of 2 pi/n, by the reflection phi => -phi and
    // by the inversion q => -q. For odd n the inversion is not one of the rotations,
    // so it halves the period. The integral over phi therefore only needs to cover
    // [0, pi/n] for even n and [0, pi/(2n)] for odd n.
    const double phi_max = (n%2 == 0) ? M_PI/n : M_PI_2/n;

    const double qr_max_outer = q*fmax(circumradius, 0.5*length);
    constant double *w_outer, *z_outer;
    const int n_outer = gauss_weights(qr_max_outer, ADAPTIVE_MAX_OUTER, &w_outer, &z_outer);

    double outer_total = 0.0;
    for (int i=0; i < n_outer; i++) {
        const double cos_theta = 0.5*(z_outer[i] + 1.0);  // [-1, 1] => [0, 1]
        const double qab = q*sqrt(1.0 - square(cos_theta));
        const double qc = q*cos_theta;

        // The cutoffs in gauss_weights are for an integral over a quarter turn. Here
        // the range is shorter, with proportionally fewer oscillations.
        const double qr_max_inner = qab*circumradius*phi_max/M_PI_2;
        constant double *w_inner, *z_inner;
        const int n_inner = gauss_weights(qr_max_inner, n_outer, &w_inner, &z_inner);

        double inner_total = 0.0;
        for (int k=0; k < n_inner; k++) {
            const double phi = 0.5*phi_max*(z_inner[k] + 1.0);  // [-1, 1] => [0, phi_max]
            double sin_phi, cos_phi;
            SINCOS(phi - M_PI/n, sin_phi, cos_phi);
            inner_total += w_inner[k]*polygon_Fsq(
                qab, cos_phi, sin_phi, cos_step, sin_step, n, half_edge, apothem);
        }
        outer_total += w_outer[i]*inner_total*square(sas_sinx_x(0.5*qc*length));
    }
    // Both sets of weights sum to 2, so divide by 4 for the average over orientations.
    const double form = 0.25*outer_total*square(length);

    // Multiply by contrast^2 and convert from [1e-12 A-1] to [cm-1]
    return 1.0e-4*square(sld - sld_solvent)*form;
}
