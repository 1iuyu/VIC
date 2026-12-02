/******************************************************************************
 * @section DESCRIPTION
 *
 * This routine performs a Gauss hypergeometric function
 *****************************************************************************/

#include "vic_run.h"

/******************************************************************************
 * @brief    This routine performs a Gauss hypergeometric function.
 *****************************************************************************/
typedef double complex dcomplex;

/* ---- module constants ---- */
static const double EPS15 = 1e-15;
static const double HYP_PI_2 = 1.57079632679489661923;
static const double HYP_INV_PI = 0.31830988618379067154;

/* ===================== 基础辅助 ===================== */

static double inf_norm(dcomplex z)
{
    return max(fabs(creal(z)), fabs(cimag(z)));
}

static dcomplex tanz(dcomplex z)
{
    return csin(z) / ccos(z);
}

static dcomplex log1p_c(dcomplex z)
{
    if (inf_norm(z) < 1.0) {
        double x = creal(z);
        double xp1 = x + 1.0;
        double log1p_x;
        if (xp1 == 1.0) {
            log1p_x = x;
        }
        else {
            log1p_x = log(xp1) * x / (xp1 - 1.0);
        }           

        double y = cimag(z);
        double yx = y / xp1;
        double yx2 = yx * yx;
        double yx2p1 = yx2 + 1.0;
        double log1p_yx2;
        if (yx2p1 == 1.0) {
            log1p_yx2 = yx2;
        }
        else {
            log1p_yx2 = log(yx2p1) * yx2 / (yx2p1 - 1.0);
        }             

        double re = log1p_x + 0.5 * log1p_yx2;
        double im = atan2(y, xp1);
        return re + im * I;
    } 
    else {
        return clog(1.0 + z);
    }
}

static dcomplex expm1_c(dcomplex z)
{
    if (inf_norm(z) < 1.0) {
        double x = creal(z);
        double exp_x = exp(x);
        double y = cimag(z);
        double sin_half_y = sin(0.5 * y);
        double expm1_x;
        if (exp_x == 1.0) {
            expm1_x = x;
        }
        else {
            expm1_x = (exp_x - 1.0) * x / log(exp_x);
        }
        double re = expm1_x - 2.0 * exp_x * sin_half_y * sin_half_y;
        double im = exp_x * sin(y);
        return re + im * I;
    } 
    else {
        return cexp(z) - 1.0;
    }
}

/* ---- Lanczos 系数表 ---- */
static void lanczos_c(double c[15])
{
    static const double tab[15] = {
         0.99999999999999709182,    57.156235665862923517,
        -59.597960355475491248,     14.136097974741747174,
        -0.49191381609762019978,    0.33994649984811888699e-4,
         0.46523628927048575665e-4,-0.98374475304879564677e-4,
         0.15808870322491248884e-3,-0.21026444172410488319e-3,
         0.21743961811521264320e-3,-0.16431810653676389022e-3,
         0.84418223983852743293e-4,-0.26190838401581408670e-4,
         0.36899182659531622704e-5
    };
    for (int i = 0; i < 15; i++) {
        c[i] = tab[i];
    }
}

/* 前向声明 */
static dcomplex log_gamma_fun(dcomplex z);
static dcomplex gamma_inv(dcomplex z);
static dcomplex gamma_ratio_diff_small_eps(dcomplex z, dcomplex eps);
static dcomplex gamma_inv_diff_eps(dcomplex z, dcomplex eps);
static dcomplex a_sum_init(int m, dcomplex eps, dcomplex gamma_inv_one_meps);
static dcomplex log_a_sum_init(int m, dcomplex eps);
static dcomplex b_sum_init_ps_one(dcomplex a, dcomplex b, dcomplex gamma_c,
                                  dcomplex gamma_inv_one_meps,
                                  dcomplex gamma_inv_eps_pa_pm,
                                  dcomplex gamma_inv_eps_pb_pm,
                                  dcomplex mzp1, int m, dcomplex eps);
static dcomplex b_sum_init_ps_infinity(dcomplex a, dcomplex c, dcomplex gamma_c,
                                       dcomplex gamma_inv_cma,
                                       dcomplex gamma_inv_one_meps,
                                       dcomplex gamma_inv_eps_pa_pm,
                                       dcomplex z, int m, dcomplex eps);
static void cv_poly_der_tab_calc(dcomplex a, dcomplex b, dcomplex c,
                                 dcomplex z, double cv_poly_der_tab[4]);
static double cv_poly_der_calc(const double cv_poly_der_tab[4], double x);
static int min_n_calc(const double cv_poly_der_tab[4]);
static dcomplex hyp_ps_zero(dcomplex a, dcomplex b, dcomplex c, dcomplex z);
static dcomplex hyp_ps_one(dcomplex a, dcomplex b, dcomplex c, dcomplex mzp1);
static dcomplex hyp_ps_infinity(dcomplex a, dcomplex b, dcomplex c, dcomplex z);
static dcomplex hyp_ps_complex_plane_rest(dcomplex a, dcomplex b, dcomplex c,
                                          dcomplex z);

/* ===================== Gamma / Lanczos ===================== */
static dcomplex log_gamma_fun(dcomplex z)
{
    double x = creal(z), y = cimag(z);
    int n = (int)round(x);
    if (z == (dcomplex)n && x <= 0.0) {
        log_err("Z IS NEGATIVE integer IN LOG_GAMMA_FUN.");
    }

    if (x >= 0.5) {
        double log_sqrt_2pi = 0.91893853320467274177;
        double g = 4.7421875;
        dcomplex z_m_0p5 = z - 0.5;
        dcomplex z_p_g_m0p5 = z_m_0p5 + g;
        dcomplex zm1 = z - 1.0;
        double c[15]; lanczos_c(c);
        dcomplex sum = c[0];
        for (int i = 1; i <= 14; i++) {
            sum += c[i] / (zm1 + i);
        }
        return log_sqrt_2pi + clog(sum) + z_m_0p5 * clog(z_p_g_m0p5)
               - z_p_g_m0p5;
    } 
    else if (y >= 0.0) {
        int nn;
        if (x < (double)n) {
            nn = n - 1;
        }
        else {
            nn = n;
        }
        double log_pi = 1.1447298858494002;
        dcomplex log_const = -0.69314718055994530942 + I * HYP_PI_2;
        dcomplex i_pi = I * CONST_PI;
        dcomplex eps = z - nn;
        dcomplex log_sin_pi_z;
        if (y > 110.0) {
            log_sin_pi_z = -i_pi * z + log_const;
        }
        else {
            log_sin_pi_z = clog(csin(CONST_PI * eps)) - i_pi * nn;
        }
        return log_pi - log_sin_pi_z - log_gamma_fun(1.0 - z);
    } 
    else {
        return conj(log_gamma_fun(conj(z)));
    }
}

static dcomplex gamma_inv(dcomplex z)
{
    double x = creal(z);
    if (x >= 0.5) {
        double log_sqrt_2pi = 0.91893853320467274177;
        double g = 4.7421875;
        dcomplex z_m_0p5 = z - 0.5;
        dcomplex z_p_g_m0p5 = z_m_0p5 + g;
        dcomplex zm1 = z - 1.0;
        double c[15]; lanczos_c(c);
        dcomplex sum = c[0];
        for (int i = 1; i <= 14; i++) {
            sum += c[i] / (zm1 + i);
        }
        return cexp(z_p_g_m0p5 - z_m_0p5 * clog(z_p_g_m0p5)
                    - log_sqrt_2pi) / sum;
    } 
    else {
        int n = (int)round(x);
        dcomplex eps = z - n;
        if (n % 2 == 0) {
            return csin(CONST_PI * eps) * HYP_INV_PI / gamma_inv(1.0 - z);
        }
        else {
            return -csin(CONST_PI * eps) * HYP_INV_PI / gamma_inv(1.0 - z);
        }
    }
}

static dcomplex gamma_ratio_diff_small_eps(dcomplex z, dcomplex eps)
{
    double g = 4.7421875;
    if (inf_norm(eps) > 0.1) {
        log_err("ONE MUST HAVE |EPS|< 0.1 IN GAMMA_RATIO_DIFF_SMALL_EPS.");
    }

    dcomplex eps_pz = z + eps;
    dcomplex z_m_0p5 = z - 0.5;
    dcomplex z_p_g_m0p5 = z_m_0p5 + g;
    dcomplex eps_pz_pg_m0p5 = z_p_g_m0p5 + eps;
    dcomplex zm1 = z - 1.0;
    dcomplex zm1_p_eps = zm1 + eps;
    double x = creal(z), eps_px = creal(eps_pz);
    int n = (int)round(x), m = (int)round(eps_px);

    if (z == (dcomplex)n && n <= 0) {
        log_err("Z IS NEGATIVE integer IN GAMMA_RATIO_DIFF_SMALL_EPS.");
    }
    if (eps_pz == (dcomplex)m && m <= 0) {
        log_err("Z + EPS IS NEGATIVE integer IN GAMMA_RATIO_DIFF_SMALL_EPS.");
    }

    double c[15]; lanczos_c(c);

    if (x >= 0.5 || eps_px >= 0.5) {
        dcomplex sum_num = 0.0, sum_den = c[0];
        for (int i = 1; i <= 14; i++) {
            dcomplex ci_zm1_pi_inv = c[i] / (zm1 + i);
            sum_num += ci_zm1_pi_inv / (zm1_p_eps + i);
            sum_den += ci_zm1_pi_inv;
        }
        if (eps != 0.0) {
            return expm1_c(z_m_0p5 * log1p_c(eps / z_p_g_m0p5)
                           + eps * clog(eps_pz_pg_m0p5) - eps
                           + log1p_c(-eps * sum_num / sum_den)) / eps;
        }
        else {
            return z_m_0p5 / z_p_g_m0p5
                   + clog(eps_pz_pg_m0p5) - 1.0 - sum_num / sum_den;
        }
    } 
    else {
        if (eps != 0.0) {
            dcomplex pi_eps = CONST_PI * eps;
            dcomplex tt = csin(pi_eps) / tanz(CONST_PI * (z - n));
            dcomplex t1_eps_z = (ccos(pi_eps) + tt)
                                * gamma_ratio_diff_small_eps(1.0 - z, -eps);
            dcomplex sin_pi_2_eps = csin(HYP_PI_2 * eps);
            dcomplex t2_eps_z =
                (2.0 * sin_pi_2_eps * sin_pi_2_eps - tt) / eps;
            dcomplex t_eps_z = t1_eps_z + t2_eps_z;
            return t_eps_z / (1.0 - eps * t_eps_z);
        } 
        else {
            return gamma_ratio_diff_small_eps(1.0 - z, -eps) - 
                   CONST_PI / tanz(CONST_PI * (z - n));
        }
    }
}

static dcomplex gamma_inv_diff_eps(dcomplex z, dcomplex eps)
{
    dcomplex eps_pz = z + eps;
    double x = creal(z);
    double eps_px = creal(eps_pz);
    int n = (int)round(x);
    int m = (int)round(eps_px);
    int is_z_neg_int = (z == (dcomplex)n) && (n <= 0);
    int is_epspz_neg_int = (eps_pz == (dcomplex)m) && (m <= 0);

    if (inf_norm(eps) > 0.10) {
        return (gamma_inv(z) - gamma_inv(eps_pz)) / eps;
    } 
    else if (eps_pz != z) {
        if (is_z_neg_int) {
            return -gamma_inv(eps_pz) / eps;
        }      
        else if (is_epspz_neg_int) {
            return  gamma_inv(z) / eps;
        }
        else {
            double z_dist = inf_norm(z + fabs((double)n));
            double ep_dist = inf_norm(eps_pz + fabs((double)m));
            if (z_dist < ep_dist) {
                return gamma_ratio_diff_small_eps(z, eps) * gamma_inv(eps_pz);
            } 
            else {
                return gamma_ratio_diff_small_eps(eps_pz, -eps) * gamma_inv(z);
            }  
        }
    } 
    else if (is_z_neg_int && is_epspz_neg_int) {
        double fact = -1.0; 
        int k = -1;
        while (k >= n) { 
            fact *= k; k--; 
        }
        return fact;
    } 
    else {
        return gamma_ratio_diff_small_eps(z, eps) * gamma_inv(eps_pz);
    }
}

static dcomplex a_sum_init(int m, dcomplex eps, dcomplex gamma_inv_one_meps)
{
    dcomplex one_meps = 1.0 - eps;
    if (one_meps - m != 1.0 - m) {
        dcomplex g = gamma_inv_one_meps;
        for (int i = 1; i <= m; i++) {
            g *= (one_meps - i);
        }
        return g / eps;
    } 
    else {
        double fact = 1.0;
        for (int n = 2; n <= m - 1; n++) {
            fact *= n;
        }
        
        return (m % 2 == 0) ? fact : -fact;
    }
}

static dcomplex log_a_sum_init(int m, dcomplex eps)
{
    dcomplex one_meps_mm = 1.0 - eps - m;
    if (one_meps_mm != 1.0 - m) {
        return -log_gamma_fun(one_meps_mm) - clog(eps);
    } 
    else {
        double log_fact = 0.0;
        for (int n = 2; n <= m - 1; n++) {
            log_fact += log((double)n);
        }
        return (m % 2 == 0) ? log_fact : log_fact + I * CONST_PI;
    }
}

/* ===================== B(z) 首项 ===================== */
static dcomplex 
b_sum_init_ps_one(dcomplex a, dcomplex b, dcomplex gamma_c,
                  dcomplex gamma_inv_one_meps,
                  dcomplex gamma_inv_eps_pa_pm,
                  dcomplex gamma_inv_eps_pb_pm,
                  dcomplex mzp1, int m, dcomplex eps)
{
    double inf_norm_eps = inf_norm(eps);
    int m_m1 = m - 1;
    dcomplex a_pm = a + m, b_pm = b + m;
    dcomplex one_meps = 1.0 - eps;
    dcomplex pi_eps = CONST_PI * eps;
    dcomplex pi_eps_pm = CONST_PI * (eps + m);
    int phase = (m % 2 == 0) ? 1 : -1;

    dcomplex gamma_inv_one_meps_mm = gamma_inv_one_meps;
    for (int i = 1; i <= m; i++) {
        gamma_inv_one_meps_mm *= (one_meps - i);
    }
        
    if (inf_norm_eps > 0.10) {
        dcomplex gamma_inv_eps_pm_p1 =
            phase * csin(pi_eps) / (pi_eps_pm * gamma_inv_one_meps_mm);
        dcomplex prod1 = gamma_inv_one_meps * gamma_inv_eps_pa_pm
                         * gamma_inv_eps_pb_pm;
        for (int n = 0; n <= m_m1; n++) {
            prod1 *= (a + n) * (b + n) / (n + 1.0);
        }
        dcomplex prod2 = gamma_inv(a) * gamma_inv(b)
                         * gamma_inv_eps_pm_p1 * cpow(mzp1, eps);
        return gamma_c * (prod1 - prod2) / eps;
    } 
    else {
        double gamma_inv_mp1 = 1.0;
        dcomplex prod_ab = 1.0;
        for (int n = 0; n <= m_m1; n++) {
            gamma_inv_mp1 /= (n + 1.0);
            prod_ab *= (a + n) * (b + n);
        }
        dcomplex z_term, gamma_inv_eps_pm_p1;
        if (one_meps - m != 1.0 - m) {
            z_term = expm1_c(eps * clog(mzp1)) / eps;
            gamma_inv_eps_pm_p1 =
                phase * csin(pi_eps) / (pi_eps_pm * gamma_inv_one_meps_mm);
        } 
        else {
            z_term = clog(mzp1);
            gamma_inv_eps_pm_p1 = gamma_inv_mp1;
        }
        dcomplex gamma_inv_a_pm = gamma_inv(a_pm);
        dcomplex gamma_inv_b_pm = gamma_inv(b_pm);
        dcomplex tmp1 = 1.0, tmp2 = m + 1;
        dcomplex prod1 = gamma_inv_eps_pa_pm * gamma_inv_eps_pb_pm *
                (gamma_inv_mp1 * gamma_inv_diff_eps(tmp1, -eps) +
                 gamma_inv_diff_eps(tmp2, eps));
        dcomplex prod2 = gamma_inv_eps_pm_p1 *
                (gamma_inv_eps_pb_pm * gamma_inv_diff_eps(a_pm, eps) +
                 gamma_inv_a_pm * gamma_inv_diff_eps(b_pm, eps));
        dcomplex prod3 = gamma_inv_a_pm * gamma_inv_b_pm
                         * gamma_inv_eps_pm_p1 * z_term;
        return gamma_c * prod_ab * (prod1 - prod2 - prod3);
    }
}

static dcomplex 
b_sum_init_ps_infinity(dcomplex a, dcomplex c, dcomplex gamma_c,
                       dcomplex gamma_inv_cma,
                       dcomplex gamma_inv_one_meps,
                       dcomplex gamma_inv_eps_pa_pm,
                       dcomplex z, int m, dcomplex eps)
{
    double inf_norm_eps = inf_norm(eps);
    dcomplex cma = c - a;
    dcomplex a_mc_p1 = a - c + 1.0;
    dcomplex cma_meps = cma - eps;
    dcomplex a_pm = a + m;
    int m_m1 = m - 1;
    dcomplex one_meps = 1.0 - eps;
    dcomplex pi_eps = CONST_PI * eps;
    dcomplex pi_eps_pm = CONST_PI * (eps + m);
    dcomplex gamma_inv_cma_meps = gamma_inv(cma_meps);
    int phase = (m % 2 == 0) ? 1 : -1;

    dcomplex gamma_inv_one_meps_mm = gamma_inv_one_meps;
    for (int i = 1; i <= m; i++) {
        gamma_inv_one_meps_mm *= (one_meps - i);
    }

    if (inf_norm_eps > 0.1) {
        dcomplex gamma_inv_eps_pm_p1 =
            phase * csin(pi_eps) / (pi_eps_pm * gamma_inv_one_meps_mm);
        dcomplex prod1 = gamma_inv_cma * gamma_inv_eps_pa_pm
                         * gamma_inv_one_meps;
        dcomplex prod2 = gamma_inv(a) * gamma_inv_cma_meps
                         * gamma_inv_eps_pm_p1 * cpow(-z, -eps);
        for (int n = 0; n <= m_m1; n++) {
            dcomplex a_pn = a + n;
            dcomplex a_mc_p1_pn = a_mc_p1 + n;
            dcomplex eps_pa_mc_p1_pn = eps + a_mc_p1_pn;
            double np1 = n + 1.0;
            prod1 *= a_pn * a_mc_p1_pn / np1;
            prod2 *= eps_pa_mc_p1_pn;
        }
        return gamma_c * (prod1 - prod2) / eps;
    } 
    else {
        int n0 = -(int)round(creal(a_mc_p1));
        int is_eps_non_zero = (one_meps - m != 1.0 - m);
        int is_n0_here = (n0 >= 0) && (n0 < m);
        double gamma_inv_mp1 = 1.0;
        dcomplex prod_a = 1.0, prod_a_mc_p1 = 1.0;
        dcomplex prod_eps_pa_mc_p1 = 1.0, sum_n0 = 0.0;
        dcomplex prod_eps_pa_mc_p1_n0 = is_n0_here ? 1.0 : 0.0;

        for (int n = 0; n <= m_m1; n++) {
            dcomplex a_pn = a + n;
            dcomplex a_mc_p1_pn = a_mc_p1 + n;
            dcomplex eps_pa_mc_p1_pn = eps + a_mc_p1_pn;
            double np1 = n + 1.0;
            prod_a *= a_pn;
            prod_a_mc_p1 *= a_mc_p1_pn;
            prod_eps_pa_mc_p1 *= eps_pa_mc_p1_pn;
            gamma_inv_mp1 /= np1;
            if (n != n0) {
                if (is_n0_here) {
                    prod_eps_pa_mc_p1_n0 *= eps_pa_mc_p1_pn;
                }
                if (is_eps_non_zero) {
                    sum_n0 += log1p_c(eps / a_mc_p1_pn);
                }
                else {
                    sum_n0 += 1.0 / a_mc_p1_pn;
                }
            }
        }
        dcomplex gamma_inv_eps_pm_p1, sum_term, z_term;
        if (is_eps_non_zero) {
            gamma_inv_eps_pm_p1 =
                phase * csin(pi_eps) / (pi_eps_pm * gamma_inv_one_meps_mm);
            sum_term = expm1_c(sum_n0) / eps;
            z_term   = expm1_c(-eps * clog(-z)) / eps;
        } 
        else {
            gamma_inv_eps_pm_p1 = gamma_inv_mp1;
            sum_term = sum_n0;
            z_term   = -clog(-z);
        }
        dcomplex prod_diff_eps = prod_eps_pa_mc_p1_n0
                                 + prod_a_mc_p1 * sum_term;
        dcomplex gamma_inv_a_pm = gamma_inv(a_pm);
        dcomplex gamma_prod1 = gamma_inv_cma * gamma_inv_eps_pa_pm;
        dcomplex tmp1 = 1.0;
        dcomplex prod1 = gamma_prod1 * gamma_inv_mp1 *
               (gamma_inv_diff_eps(tmp1, -eps) * prod_eps_pa_mc_p1 -
               gamma_inv_one_meps * prod_diff_eps);
        tmp1 = m + 1;
        dcomplex prod_2a = gamma_prod1 * gamma_inv_diff_eps(tmp1, eps);
        dcomplex prod_2b = gamma_inv_cma * gamma_inv_eps_pm_p1
                           * gamma_inv_diff_eps(a_pm, eps);
        dcomplex prod_2c = gamma_inv_eps_pm_p1 * gamma_inv_a_pm
                           * (gamma_inv_diff_eps(cma, -eps)
                              + gamma_inv_cma_meps * z_term);
        dcomplex prod2 = prod_eps_pa_mc_p1
                         * (prod_2a - prod_2b - prod_2c);
        return gamma_c * prod_a * (prod1 + prod2);
    }
}

/* ===================== 收敛性辅助 ===================== */

static void cv_poly_der_tab_calc(dcomplex a, dcomplex b, dcomplex c,
                                 dcomplex z, double tab[4])
{
    double re_a = creal(a), im_a = cimag(a), mod_a2 = re_a*re_a + im_a*im_a;
    double re_b = creal(b), im_b = cimag(b), mod_b2 = re_b*re_b + im_b*im_b;
    double re_c = creal(c), im_c = cimag(c), mod_c2 = re_c*re_c + im_c*im_c;
    double re_z = creal(z), im_z = cimag(z), mod_z2 = re_z*re_z + im_z*im_z;
    tab[0] = 2.0 * ((re_a * mod_b2 + re_b * mod_a2) * mod_z2 - re_c - mod_c2);
    tab[1] = 2.0 * ((mod_a2 + mod_b2 + 4.0 * re_a * re_b) * mod_z2 -
                     1.0 - 4.0 * re_c - mod_c2);
    tab[2] = 6.0 * ((re_a + re_b) * mod_z2 - re_c - 1.0);
    tab[3] = 4.0 * (mod_z2 - 1.0);
}

static double cv_poly_der_calc(const double tab[4], double x)
{
    return tab[0] + x*(tab[1] + x*(tab[2] + x*tab[3]));
}

static int min_n_calc(const double tab[4])
{
    double c1 = tab[1], c2 = tab[2], three_c3 = 3.0*tab[3];
    double delta = c2*c2 - three_c3*c1;
    if (delta <= 0.0) {
        return 0;
    }
    double largest_root = -(c2 + sqrt(delta)) / three_c3;
    int r = (int)ceil(largest_root);
    return r > 0 ? r : 0;
}

/* ===================== 各区域级数 ===================== */

static dcomplex hyp_ps_zero(dcomplex a, dcomplex b, dcomplex c, dcomplex z)
{
    int na = abs((int)round(creal(a)));
    int nb = abs((int)round(creal(b)));
    dcomplex term = 1.0, sum = 1.0;
    if (a == (dcomplex)(-na)) {
        for (int n = 0; n <= na - 1; n++) {
            term = term * z * (a + n) * (b + n) /
                  ((n + 1.0) * (c + n));
            sum += term;
        }
        return sum;
    } 
    else if (b == (dcomplex)(-nb)) {
        for (int n = 0; n <= nb - 1; n++) {
            term = term * z * (a + n) * (b + n)
                   / ((n + 1.0) * (c + n));
            sum += term;
        }
        return sum;
    } 
    else {
        double tab[4];
        cv_poly_der_tab_calc(a, b, c, z, tab);
        int possible_false_cv = 1;
        int min_n = min_n_calc(tab);
        int n = 0;
        while (possible_false_cv || inf_norm(term) > EPS15) {
            term = term * z * (a + n) * (b + n)
                   / ((n + 1.0) * (c + n));
            sum += term;
            if (possible_false_cv && n > min_n) {
                possible_false_cv =
                    (cv_poly_der_calc(tab, (double)n) > 0.0);
            }
            n++;
        }
        return sum;
    }
}

static dcomplex hyp_ps_one(dcomplex a, dcomplex b, dcomplex c, dcomplex mzp1)
{
    int m = (int)round(creal(c - a - b));
    int m_m2 = m - 2, m_p1 = m + 1;
    int phase = (m % 2 == 0) ? 1 : -1;
    dcomplex eps = c - a - b - m;
    dcomplex eps_pm = eps + m, eps_pm_p1 = eps_pm + 1.0;
    dcomplex a_pm = a + m, b_pm = b + m;
    dcomplex one_meps = 1.0 - eps, one_meps_mm = one_meps - m;
    dcomplex eps_pa = eps + a, eps_pb = eps + b;
    dcomplex pi_eps = CONST_PI * eps;
    dcomplex eps_pa_pm = eps_pa + m, eps_pb_pm = eps_pb + m;
    dcomplex gamma_c = 1.0 / gamma_inv(c);
    dcomplex gamma_inv_eps_pa_pm = gamma_inv(eps_pa_pm);
    dcomplex gamma_inv_eps_pb_pm = gamma_inv(eps_pb_pm);
    dcomplex gamma_prod = gamma_c * gamma_inv_eps_pa_pm
                          * gamma_inv_eps_pb_pm;
    dcomplex gamma_inv_one_meps = gamma_inv(one_meps);
    dcomplex a_term;
    if (m == 0) {
        a_term = 0.0;
    } 
    else if (inf_norm(one_meps_mm
               * (clog(1.0 + cabs(one_meps_mm)) - 1.0)) < 300.0) {
        a_term = gamma_prod * a_sum_init(m, eps, gamma_inv_one_meps);
    } 
    else {
        a_term = cexp(log_gamma_fun(c) - log_gamma_fun(eps_pa_pm)
                      - log_gamma_fun(eps_pb_pm) + log_a_sum_init(m, eps));
        if (cimag(a) == 0.0 && cimag(b) == 0.0 && cimag(c) == 0.0) {
            a_term = creal(a_term);
        }
    }
    dcomplex a_sum = a_term;
    dcomplex pow_mzp1_m = cpow(mzp1, m);
    dcomplex b_term = b_sum_init_ps_one(a, b, gamma_c, gamma_inv_one_meps,
                                        gamma_inv_eps_pa_pm,
                                        gamma_inv_eps_pb_pm,
                                        mzp1, m, eps) * pow_mzp1_m;
    dcomplex prod_b = pow_mzp1_m;
    for (int n = 0; n <= m_m2; n++) {
        dcomplex ratio = (a + n) * (b + n) / (n + 1.0);
        a_term = a_term * mzp1 * ratio / (n + one_meps_mm);
        a_sum += a_term;
        prod_b *= ratio;
    }
    if (m > 0) {
        prod_b = prod_b * (a + m - 1.0) * (b + m - 1.0) / (double)m;
    }
    dcomplex b_extra_term = prod_b * gamma_prod * gamma_inv_one_meps;
    dcomplex b_sum = b_term;
    double b_prec = EPS15 * inf_norm(b_term);

    double cv1[4], cv2[4];
    cv_poly_der_tab_calc(a, b, one_meps_mm, mzp1, cv1);
    cv_poly_der_tab_calc(eps_pb_pm, eps_pa_pm, eps_pm_p1, mzp1, cv2);
    int min_n = min_n_calc(cv1); 
    int t = min_n_calc(cv2);
    if (t > min_n) {
        min_n = t;
    }
    int possible_false_cv = 1, n = 0;
    while (possible_false_cv || inf_norm(b_term) > b_prec) {
        double n_pm_p1 = n + m_p1, n_p1 = n + 1.0;
        dcomplex a_pm_pn = a_pm + n, b_pm_pn = b_pm + n;
        dcomplex eps_pm_p1_pn = eps_pm_p1 + n;
        dcomplex n_p1_meps = one_meps + n;
        dcomplex eps_pa_pm_pn = eps_pa_pm + n;
        dcomplex eps_pb_pm_pn = eps_pb_pm + n;
        dcomplex prod1 = eps_pa_pm_pn * eps_pb_pm_pn;
        dcomplex prod2 = eps_pm_p1_pn * n_p1;
        dcomplex prod3 = a_pm_pn * b_pm_pn;
        b_term = mzp1 * (b_term * prod1 / prod2 +
                 b_extra_term * (prod3 / n_pm_p1 -
                 a_pm_pn - b_pm_pn - eps + prod1 / n_p1) / 
                (eps_pm_p1_pn * n_p1_meps));
        b_sum += b_term;
        b_extra_term = b_extra_term * mzp1 * prod3 / 
                        (n_pm_p1 * n_p1_meps);
        if (possible_false_cv && n > min_n) {
            possible_false_cv =
                (cv_poly_der_calc(cv1, (double)n) > 0.0) ||
                (cv_poly_der_calc(cv2, (double)n) > 0.0);
        }
        n++;
    }
    if (eps == 0.0) {
        return (dcomplex)phase * (a_sum + b_sum);
    }
    else {
        return (dcomplex)phase * (a_sum + b_sum) *
                pi_eps / csin(pi_eps);
    }
}

static dcomplex hyp_ps_infinity(dcomplex a, dcomplex b, dcomplex c, dcomplex z)
{
    int m = (int)round(creal(b - a));
    int m_m2 = m - 2, m_p1 = m + 1;
    int phase = (m % 2 == 0) ? 1 : -1;
    dcomplex eps = b - a - m;
    dcomplex a_mc_p1 = 1.0 - c + a;
    dcomplex one_meps = 1.0 - eps, one_meps_mm = one_meps - m;
    dcomplex a_pm = a + m, a_mc_p1_pm = a_mc_p1 + m;
    dcomplex cma = c - a, eps_pa = eps + a;
    dcomplex eps_pm = eps + m, eps_pm_p1 = eps_pm + 1.0;
    dcomplex eps_pa_mc_p1_pm = eps + a_mc_p1_pm;
    dcomplex pi_eps = CONST_PI * eps, eps_pa_pm = eps_pa + m;
    dcomplex gamma_c = 1.0 / gamma_inv(c);
    dcomplex gamma_inv_eps_pa_pm = gamma_inv(eps_pa_pm);
    dcomplex gamma_inv_one_meps = gamma_inv(one_meps);
    dcomplex gamma_inv_cma = gamma_inv(cma);
    dcomplex z_inv = 1.0 / z;
    dcomplex pow_mz_ma = cpow(-z, -a);
    dcomplex gamma_prod = gamma_c * gamma_inv_cma * gamma_inv_eps_pa_pm;
    dcomplex a_term;
    if (m == 0) {
        a_term = 0.0;
    } 
    else if (inf_norm(one_meps_mm
               * (clog(1.0 + cabs(one_meps_mm)) - 1.0)) < 300.0) {
        a_term = gamma_prod * a_sum_init(m, eps, gamma_inv_one_meps);
    } 
    else {
        a_term = cexp(log_gamma_fun(c) - log_gamma_fun(cma)
                      - log_gamma_fun(b) + log_a_sum_init(m, eps));
        if (cimag(a) == 0.0 && cimag(b) == 0.0 && cimag(c) == 0.0) {
            a_term = creal(a_term);
        }
    }
    dcomplex a_sum = a_term;
    dcomplex pow_z_inv_m = cpow(z_inv, m);
    dcomplex b_term = b_sum_init_ps_infinity(a, c, gamma_c, gamma_inv_cma,
                                             gamma_inv_one_meps,
                                             gamma_inv_eps_pa_pm,
                                             z, m, eps) * pow_z_inv_m;
    dcomplex prod_b = pow_z_inv_m;
    for (int n = 0; n <= m_m2; n++) {
        dcomplex ratio = (a + n) * (a_mc_p1 + n) / (n + 1.0);
        a_term = a_term * z_inv * ratio / (n + one_meps_mm);
        a_sum += a_term;
        prod_b *= ratio;
    }
    if (m > 0) {
        prod_b = prod_b * (a + m - 1.0) * (a_mc_p1 + m - 1.0) / (double)m;
    }
    dcomplex b_extra_term = prod_b * gamma_prod * gamma_inv_one_meps;
    dcomplex b_sum = b_term;
    double b_prec = EPS15 * inf_norm(b_term);

    double cv1[4], cv2[4];
    cv_poly_der_tab_calc(a, a_mc_p1, one_meps_mm, z_inv, cv1);
    cv_poly_der_tab_calc(b, eps_pa_mc_p1_pm, eps_pm_p1, z_inv, cv2);
    int min_n = min_n_calc(cv1); 
    int t = min_n_calc(cv2);
    if (t > min_n) {
        min_n = t;
    }
    int possible_false_cv = 1, n = 0;
    while (possible_false_cv || inf_norm(b_term) > b_prec) {
        double n_pm_p1 = n + m_p1, n_p1 = n + 1.0;
        dcomplex a_pm_pn = a_pm + n;
        dcomplex a_mc_p1_pm_pn = a_mc_p1_pm + n;
        dcomplex eps_pm_p1_pn = eps_pm_p1 + n;
        dcomplex n_p1_meps = n_p1 - eps;
        dcomplex eps_pa_pm_pn = eps_pa_pm + n;
        dcomplex eps_pa_mc_p1_pm_pn = eps_pa_mc_p1_pm + n;
        dcomplex prod1 = eps_pa_pm_pn * eps_pa_mc_p1_pm_pn;
        dcomplex prod2 = eps_pm_p1_pn * n_p1;
        dcomplex prod3 = a_pm_pn * a_mc_p1_pm_pn;
        b_term = z_inv * (b_term * prod1 / prod2 +
                 b_extra_term * (prod3 / n_pm_p1 -
                 a_pm_pn - a_mc_p1_pm_pn - eps + prod1 / n_p1) /
                 (eps_pm_p1_pn * n_p1_meps));
        b_sum += b_term;
        b_extra_term = b_extra_term * z_inv * prod3
                       / (n_pm_p1 * n_p1_meps);
        if (possible_false_cv && n > min_n) {
            possible_false_cv =
                (cv_poly_der_calc(cv1, (double)n) > 0.0) ||
                (cv_poly_der_calc(cv2, (double)n) > 0.0);
        }
        n++;
    }
    if (eps == 0.0) {
        return (dcomplex)phase * pow_mz_ma * (a_sum + b_sum);
    }
    else {
        return (dcomplex)phase * pow_mz_ma * (a_sum + b_sum)
               * pi_eps / csin(pi_eps);
    }
}

static dcomplex hyp_ps_complex_plane_rest(dcomplex a, dcomplex b, dcomplex c,
                                          dcomplex z)
{
    double abs_z = cabs(z);
    dcomplex z0, zc, zc_z0_ratio, z0_term1, z0_term2;
    dcomplex hyp_ps_z0, dhyp_ps_z0;
    if (abs_z < 1.0) {
        z0 = 0.9 * z / abs_z;
        zc = z - z0;
        zc_z0_ratio = zc / (z0 * (1.0 - z0));
        z0_term1 = 2.0 * z0 - 1.0;
        z0_term2 = c - (a + b + 1.0) * z0;
        hyp_ps_z0 = hyp_ps_zero(a, b, c, z0);
        dhyp_ps_z0 = hyp_ps_zero(a + 1.0, b + 1.0, c + 1.0, z0) * a * b / c;
    } 
    else {
        z0 = 1.1 * z / abs_z;
        zc = z - z0;
        zc_z0_ratio = zc / (z0 * (1.0 - z0));
        z0_term1 = 2.0 * z0 - 1.0;
        z0_term2 = c - (a + b + 1.0) * z0;
        hyp_ps_z0 = hyp_ps_infinity(a, b, c, z0);
        dhyp_ps_z0 = hyp_ps_infinity(a + 1.0, b + 1.0, c + 1.0, z0) * a * b / c;
    }
    dcomplex an = hyp_ps_z0, anp1 = zc * dhyp_ps_z0;
    dcomplex res = an + anp1;
    double prec = EPS15 * (inf_norm(an) + inf_norm(anp1));
    int n = 0;
    while (inf_norm(an) > prec) {
        dcomplex anp2 = zc_z0_ratio *
               (anp1 * ((double)n * z0_term1 - z0_term2) +
                an * zc * (a + n) * (b + n) / (n + 1.0)) /
               (n + 2.0);
        res += anp2;
        n++;
        an = anp1;
        anp1 = anp2;
    }
    return res;
}

/* ===================== 主函数 ===================== */
dcomplex 
gauss_hyp(dcomplex a, dcomplex b, dcomplex c, dcomplex z)
{
    double re_a = creal(a), re_b = creal(b), re_c = creal(c);
    int na = (int)round(re_a), nb = (int)round(re_b), nc = (int)round(re_c);
    int is_a_neg_int = (a == (dcomplex)na) && (na <= 0);
    int is_b_neg_int = (b == (dcomplex)nb) && (nb <= 0);
    int is_c_neg_int = (c == (dcomplex)nc) && (nc <= 0);
    dcomplex zm1 = z - 1.0;

    if (is_c_neg_int) {
        double abs_z = cabs(z);
        dcomplex z_over_zm1 = z / zm1;
        double abs_z_over_zm1 = cabs(z_over_zm1);
        if (is_a_neg_int && nc < na) {
            if (z == 1.0 || abs_z < abs_z_over_zm1) {
                return hyp_ps_zero(a, b, c, z);
            }
            else {
                return cpow(-zm1, -a) * hyp_ps_zero(a, c - b, c, z_over_zm1);
            }       
        }
        else if (is_b_neg_int && nc < nb) {
            if (z == 1.0 || abs_z < abs_z_over_zm1) {
                return hyp_ps_zero(a, b, c, z);
            }
            else {
                return cpow(-zm1, -b) * hyp_ps_zero(b, c - a, c, z_over_zm1);
            }
        } 
        else {
            log_warn("2F1 UNDEFINED.");
            return 0.0;
        }
    }
    if (is_a_neg_int) {
        double abs_z = cabs(z);
        dcomplex z_over_zm1 = z / zm1;
        double abs_z_over_zm1 = cabs(z_over_zm1);
        if (z == 1.0 || abs_z < abs_z_over_zm1) {
            return hyp_ps_zero(a, b, c, z);
        }
        else {
            return cpow(-zm1, -a) * hyp_ps_zero(a, c - b, c, z_over_zm1);
        }
    } 
    else if (is_b_neg_int) {
        double abs_z = cabs(z);
        dcomplex z_over_zm1 = z / zm1;
        double abs_z_over_zm1 = cabs(z_over_zm1);
        if (z == 1.0 || abs_z < abs_z_over_zm1) {
            return hyp_ps_zero(a, b, c, z);
        }
        else {
            return cpow(-zm1, -b) * hyp_ps_zero(b, c - a, c, z_over_zm1);
        }
    }
    if (creal(z) >= 1.0 && cimag(z) == 0.0) {
        dcomplex z_shift = creal(z) + I * (-1e-307);
        return gauss_hyp(a, b, c, z_shift);
    }

    int ab_condition = (re_b >= re_a);
    int cab_condition = (re_c >= re_a + re_b);
    if (!ab_condition || !cab_condition) {
        if (!ab_condition && cab_condition) {
            return gauss_hyp(b, a, c, z);
        }
        else if (!cab_condition && ab_condition) {
            return cpow(-zm1, c - a - b) * gauss_hyp(c - b, c - a, c, z);
        }
        else {
            return cpow(-zm1, c - a - b) * gauss_hyp(c - a, c - b, c, z);
        }
    }

    double abs_zm1 = cabs(zm1);
    if (abs_zm1 < 1e-5) {
        return hyp_ps_one(a, b, c, -zm1);
    }
    double abs_z = cabs(z);
    double abs_z_over_zm1 = abs_z / abs_zm1;
    double abs_z_inv = 1.0 / abs_z;
    double abs_zm1_over_z = 1.0 / abs_z_over_zm1;
    double abs_zm1_inv = 1.0 / abs_zm1;

    int is_cmb_small = inf_norm(c - b) < 5.0;
    int are_ac_small = (inf_norm(a) < 5.0) && (inf_norm(c) < 5.0);
    int are_abc_small = are_ac_small && (inf_norm(b) < 5.0);
    int are_a_cmb_c_small = are_ac_small && is_cmb_small;

    static const double r_table[5] = {0.5, 0.6, 0.7, 0.8, 0.9};
    for (int i = 0; i < 5; i++) {
        double r = r_table[i];
        if (abs_z <= r) {
            return hyp_ps_zero(a, b, c, z);
        }
        if (is_cmb_small && abs_z_over_zm1 <= r) {
            return cpow(-zm1, -a) *
                   hyp_ps_zero(a, c - b, c, z / zm1);
        }
    }
    for (int i = 0; i < 5; i++) {
        double r = r_table[i];
        if (abs_z_inv <= r) {
            return hyp_ps_infinity(a, b, c, z);
        }
        if (is_cmb_small && abs_zm1_over_z <= r) {
            return cpow(-zm1, -a)
                   * hyp_ps_infinity(a, c - b, c, z / zm1);
        }
        if (are_abc_small && abs_zm1 <= r) {
            return hyp_ps_one(a, b, c, -zm1);
        }
        if (are_a_cmb_c_small && abs_zm1_inv <= r) {
            return cpow(-zm1, -a) *
                   hyp_ps_one(a, c - b, c, -1.0 / zm1);
        }
    }

    return hyp_ps_complex_plane_rest(a, b, c, z);
}

/******************************************************************************
* @brief    This subroutine computes hypergeometric function with real 
            arguments into real result.
******************************************************************************/
double gauss_hyp_wrapper(double a_real, double b_real,
                         double c_real, double z_real)
{
    double complex a_complex = a_real + 0.0 * I;
    double complex b_complex = b_real + 0.0 * I;
    double complex c_complex = c_real + 0.0 * I;
    double complex z_complex = z_real + 0.0 * I;

    double complex result = gauss_hyp(a_complex, b_complex,
                                      c_complex, z_complex);

    return creal(result);
}