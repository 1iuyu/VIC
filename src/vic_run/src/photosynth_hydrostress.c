/******************************************************************************
* @section DESCRIPTION
*
* This routine computes canopy stomatal resistance and foliage photosynthesis
* based on plant hydraulic stress scheme.
******************************************************************************/

#include "vic_run.h"

/******************************************************************************
* @section PRIVATE_FUNCTION.
*
* Internal helper functions.
******************************************************************************/
static double ft(double leaf_T, double ha);
static double fth(double leaf_T, double hd, double se, double scalef);
static double fth25(double hd, double se);
static double plc(double matric, double matric_50);
static double d1plc(double matric, double matric_50);
static int solve_quadratic(double a, double b, double c, double *r1, double *r2);
static int hybrid_PHS(size_t, double *, double *, double *, double *, double *,
                double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                double, double, double, double, double *, double *,
                cell_data_struct *, soil_con_struct *, 
                veg_var_struct *, veg_lib_struct *);
static int brent_PHS(size_t, double, double, double, double, double, double, double, double, 
                double, double *, double, double, double, double, double, double,
                double, double, double, double, double, double, double, double, double,
                double, double, double, double, double, double, double, double, double,
                double *, double *, double *, double *, double *, double *,
                cell_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
static int ci_func_PHS(bool, size_t, double, double, double *, double *, double *, double *,
                double *, double *, double *, double, double, double, double,
                double, double, double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                double, double, double, double, double, double, double,
                cell_data_struct *, soil_con_struct *, veg_var_struct *, veg_lib_struct *);
static int calc_stress(double *, double *, double *, double, double, double, double,
                double, double, double, double, cell_data_struct *, 
                soil_con_struct *, veg_var_struct *, veg_lib_struct *);
static int spacF(double *, double *, double *, double, double, cell_data_struct *, 
                soil_con_struct *, veg_var_struct *, veg_lib_struct *);
static int getvegwp(double *, double, double *, double *, double, double, 
                double *, double, double, double, cell_data_struct *, 
                soil_con_struct *, veg_var_struct *, veg_lib_struct *);
static int get_qflx(bool, double, double, double, double, double, double, 
                double *, double *, double *, double *, veg_var_struct *);

/******************************************************************************
* @section PUBLICLY_FUNCTION.
*
* Calculate canopy photosynthesis and stomatal resistance as described by 
* Bonan et al (2011) JGR, 116, doi:10.1029/2010JG001593 and extended to 
* a multi-layer canopy.
******************************************************************************/
int
photosynth_hydrostress(double            thm,
                       double            daylen,
                       double            esat_T,
                       double            qsat_T,
                       double            vp_over,
                       double            Qair_over,
                       double            pressure,
                       double            air_density,
                       double            Tfoliage,
                       double           *conductivity,
                       cell_data_struct *cell,
                       soil_con_struct  *soil_con,
                       veg_var_struct   *veg_var,
                       veg_lib_struct   *veg_lib)
{   
    extern parameters_struct param;
    size_t i, Ncanopy = veg_var->Ncanopy;
    double *aPAR_sun = veg_var->aPAR_sun;
    double *aPAR_sha = veg_var->aPAR_sha;
    double *dz_soil = soil_con->dz_soil;
    double *root = cell->root;
    double *LAI_z = veg_var->LAI_z;
    double *LAIsun_z = veg_var->LAIsun_z;
    double *LAIsha_z = veg_var->LAIsha_z;
    double *hksr_int = cell->hksr_int; // soil-root interface conductance (mm/s)
    double *mat_VEG = veg_var->mat_VEG; // 水势：0-阳叶，1-阴叶，2-木质部，3-根部
    // initialize variables
    double f_N = 0.0;
    double Ra_leaf = cell->Ra_leaf;
    double CF = pressure / (CONST_RGAS * thm) * 1.0e6;
    double gb_mol = 1.0 / Ra_leaf * CF;
    double atmosO2 = pressure * param.PHOTO_OX;
    double atmosCO2 = pressure * param.PHOTO_CX;
    double rho_root = 0.0;
    double froot_leaf = veg_lib->froot_leaf;
    double NetLAI = veg_var->NetLAI;
    double NetSAI = veg_var->NetSAI;
    double *matric = cell->matric;
    double *ac_sun = veg_var->ac_sun;
    double *ac_sha = veg_var->ac_sha;
    double *ag_sun = veg_var->ag_sun;
    double *ag_sha = veg_var->ag_sha;
    double *aj_sun = veg_var->aj_sun;
    double *aj_sha = veg_var->aj_sha;
    double *ap_sun = veg_var->ap_sun;
    double *ap_sha = veg_var->ap_sha;
    double *an_sun = veg_var->an_sun;
    double *an_sha = veg_var->an_sha;
    double *zc_soil = soil_con->zc_soil;
    // High temperature deactivation
    double lmrc = fth25(param.PHOTO_LMRHD, param.PHOTO_LMRSE);
    double max_daylen = cell->max_daylen;
    double daylen_fact = min(1.0, max(0.01, (daylen * daylen) / (max_daylen * max_daylen)));
    // 计算常数：根横截面积 (m2)
    double xsec_root = CONST_PI * pow(param.SOIL_RROOT, 2.0);
    
    for (i = 0; i < cell->Nroot; i++) {
        // 根生物量密度：g biomass/m3 soil
        rho_root = 2.0 * param.PHOTO_CROOT * root[i] / dz_soil[i];
        rho_root = max(2.0, rho_root);
        double rlen_dens = rho_root / (xsec_root * param.SOIL_RHOROOT);
        // 根面积指数 (RAI)
        double rai = (NetLAI + NetSAI) * froot_leaf * root[i];
        // 粗根长度 - 使用指定的侧向长度
        double croot_length = 0.25; // specified lateral coarse root length [m]
        double r_soil = sqrt(1.0 / (CONST_PI * rlen_dens));
        double hk_soil = conductivity[i] / r_soil;
        double fs = plc(matric[i], veg_lib->matric50);
        double hk_root = (fs * rai * veg_lib->kroot_max) / (croot_length + zc_soil[i]);
        hk_soil = max(hk_soil, param.PHOTO_MINCONDUCT);
        hk_root = max(hk_root, param.PHOTO_MINCONDUCT);
        // 计算土壤和根的总阻力，然后取倒数得到总导水率
        double Ra_total = 1.0 / hk_soil + 1.0 / hk_root;
        // 对于表层土壤，明确设置导水率为0
        if (rai * root[i] > 0.0 && i > 0) {
            hksr_int[i] = 1.0 / Ra_total;
        } 
        else {
            hksr_int[i] = 0.0;
        }
    }
    // Miscellaneous parameters
    double sco  = 0.5 * param.PHOTO_OX / param.PHOTO_CP;
    double cp25 = 0.5 * atmosO2 / sco;
    double KC = param.PHOTO_KC * pressure * ft(Tfoliage, param.PHOTO_EC);
    double KO = param.PHOTO_KO * pressure * ft(Tfoliage, param.PHOTO_EO);
    double CP = cp25 * ft(Tfoliage, param.PHOTO_EP);
    // 叶片氮浓度
    double lnc = min(1.0 / (veg_lib->leaf_CN * veg_lib->SLA_top), 10.0);
    double vcmax25 = lnc * veg_lib->fN_rub * param.PHOTO_FNR * param.PHOTO_SACT * daylen_fact;
    double jmax25 = ((2.59 - 0.035 * min(max((Tfoliage - CONST_TKFRZ), 
                        11.0), 35.0)) * vcmax25);
    double tpu25 = param.PHOTO_FTPU * vcmax25;
    double kp25 = param.PHOTO_FKP * vcmax25;
    // 氮衰减系数
    if (daylen_fact == 0.0) {
        f_N = 0.0;
    }
    else {
        f_N = exp(0.00963 * vcmax25 / daylen_fact - 2.43);
    }
    // Leaf maintenance respiration in proportion to vcmax25
    double lmr25top = 0.0;
    if (veg_lib->Ctype == PHOTO_C3) {
        lmr25top = vcmax25 * param.PHOTO_LRESC3; // C3_veg = 0.015;
    }
    else {
        lmr25top = vcmax25 * param.PHOTO_LRESC4; // C4_veg = 0.025;
    }
    // 遍历冠层
    bool light_inhibit = false; // 是否存在光抑制
    double bsun, bsha;
    double ci_sun, ci_sha;
    double vcmax_sun, vcmax_sha;
    double tpu_sun, tpu_sha;
    double kp_sun, kp_sha;
    double jmax_sun, jmax_sha;
    double hs, gs;
    double cs_sun = 0.0;
    double cs_sha = 0.0;
    double gs_mol_sun = 0.0;
    double gs_mol_sha = 0.0;
    double Ra_sun[MAX_CANOPYS] = {0};
    double Ra_sha[MAX_CANOPYS] = {0};
    double lmr_sun[MAX_CANOPYS] = {0};
    double lmr_sha[MAX_CANOPYS] = {0};
    // 初始化光合作用和水分胁迫变量
    double LAIcanopy = 0.0;
    double nscaler_sun[MAX_CANOPYS] = {0};
    double nscaler_sha[MAX_CANOPYS] = {0};
    // 在循环之前检查是否是夜间
    bool is_night = true;
    for (i = 0; i < Ncanopy; i++) {
        if (aPAR_sun[i] > 0.0) {
            is_night = false;
            break;
        }
    }
    for (i = 0; i < Ncanopy; i++) {
        if (i == 0) {
            LAIcanopy = 0.5 * LAI_z[i];
        }
        else {
            LAIcanopy += 0.5 * (LAI_z[i-1] + LAI_z[i]);
        }
        if (Ncanopy == 1) {
            nscaler_sun[i] = veg_var->ksun_vcmax;
            nscaler_sha[i] = veg_var->ksha_vcmax;
        }
        else {
            nscaler_sun[i] = exp(-f_N * LAIcanopy);
            nscaler_sha[i] = exp(-f_N * LAIcanopy);
        }
        // 维护呼吸
        double lmr25_sun = lmr25top * nscaler_sun[i];
        double lmr25_sha = lmr25top * nscaler_sha[i];

        if (veg_lib->Ctype == PHOTO_C3) {
            lmr_sun[i] = lmr25_sun * ft(Tfoliage, param.PHOTO_EL) * 
                        fth(Tfoliage, param.PHOTO_LMRHD, param.PHOTO_LMRSE, lmrc);
            lmr_sha[i] = lmr25_sha * ft(Tfoliage, param.PHOTO_EL) * 
                        fth(Tfoliage, param.PHOTO_LMRHD, param.PHOTO_LMRSE, lmrc);
        } 
        else {
            lmr_sun[i] = lmr25_sun * pow(2.0, (Tfoliage - 298.15) / 10.0); // Q10 = 2.0, 298.15K = 25C
            lmr_sun[i] /= (1.0 + exp(1.3 * (Tfoliage - 328.15))); // 高温抑制，328.15K = 55C
            lmr_sha[i] = lmr25_sha * pow(2.0, (Tfoliage - 298.15) / 10.0);
            lmr_sha[i] /= (1.0 + exp(1.3 * (Tfoliage - 328.15)));
        }
        // 低LAI时减少lmr
        lmr_sun[i] *= min((0.2 * exp(3.218 * LAI_z[i])), 1.0);
        lmr_sha[i] *= min((0.2 * exp(3.218 * LAI_z[i])), 1.0);
        // 光抑制
        if (light_inhibit && aPAR_sun[i] > 0.0) {
            lmr_sun[i] *= 0.67;
        }
        if (light_inhibit && aPAR_sha[i] > 0.0) {
            lmr_sha[i] *= 0.67;
        }
    }
    if (is_night) {
        // 设置临时signal
        mat_VEG[0] = 1.0;
        // 夜间或无光照条件下，光合作用为0，维护呼吸仍然存在
        double gsminsun = veg_lib->medlynint;
        double gsminsha = veg_lib->medlynint;
        // 调用calc_stress函数计算水分胁迫因子
        calc_stress(&bsun, &bsha, 
                    mat_VEG, thm, gb_mol, 
                    qsat_T, Qair_over,
                    pressure, air_density,
                    gsminsun, gsminsha, 
                    cell, soil_con, 
                    veg_var, veg_lib);
        
        // 对所有冠层应用相同结果
        for (i = 0; i < Ncanopy; i++) {
            ac_sun[i] = 0.0;
            ac_sha[i] = 0.0;
            ag_sun[i] = 0.0;
            ag_sha[i] = 0.0;
            aj_sun[i] = 0.0;
            aj_sha[i] = 0.0;
            an_sun[i] = 0.0 - bsun * lmr_sun[i];
            an_sha[i] = 0.0 - bsha * lmr_sha[i];
            ap_sun[i] = 0.0;
            ap_sha[i] = 0.0;
            
            Ra_sun[i] = min(param.PHOTO_RSMAX, 1.0 / (max(bsun * gsminsun, 1.0)) * CF);
            Ra_sha[i] = min(param.PHOTO_RSMAX, 1.0 / (max(bsha * gsminsha, 1.0)) * CF);
        }
    } 
    else {
        for (i = 0; i < Ncanopy; i++) {
            // 白天计算光合作用
            if (aPAR_sun[i] > 0.0) {
                // Vcmax, Jmax, TPU 的温度调整
                double vcmaxse = (668.39 - 1.07 * min(max((Tfoliage - CONST_TKFRZ), 11.0), 35.0));
                double jmaxse = (659.70 - 0.75 * min(max((Tfoliage - CONST_TKFRZ), 11.0), 35.0));
                double tpuse = (668.39 - 1.07 * min(max((Tfoliage - CONST_TKFRZ), 11.0), 35.0));
                // 高温度抑制的缩放因子
                double vcmaxc = fth25(param.PHOTO_DV, vcmaxse);
                double jmaxc = fth25(param.PHOTO_DJ, jmaxse);
                double tpuc = fth25(param.PHOTO_DT, tpuse);
                
                vcmax_sun = vcmax25 * nscaler_sun[i] * ft(Tfoliage, param.PHOTO_EV) * 
                                        fth(Tfoliage, param.PHOTO_DV, vcmaxse, vcmaxc);
                jmax_sun = jmax25 * nscaler_sun[i] * ft(Tfoliage, param.PHOTO_EJ) * 
                                        fth(Tfoliage, param.PHOTO_DJ, jmaxse, jmaxc);
                tpu_sun = tpu25 * nscaler_sun[i] * ft(Tfoliage, param.PHOTO_ET) * 
                                        fth(Tfoliage, param.PHOTO_DT, tpuse, tpuc);
                
                vcmax_sha = vcmax25 * nscaler_sha[i] * ft(Tfoliage, param.PHOTO_EV) * 
                                        fth(Tfoliage, param.PHOTO_DV, vcmaxse, vcmaxc);
                jmax_sha = jmax25 * nscaler_sha[i] * ft(Tfoliage, param.PHOTO_EJ) * 
                                        fth(Tfoliage, param.PHOTO_DJ, jmaxse, jmaxc);
                tpu_sha = tpu25 * nscaler_sha[i] * ft(Tfoliage, param.PHOTO_ET) * 
                                        fth(Tfoliage, param.PHOTO_DT, tpuse, tpuc);
                
                if (veg_lib->Ctype == PHOTO_C4) {
                    // C4植物的温度响应
                    double temp_factor_sun = pow(2.0, (Tfoliage - (CONST_TKFRZ + 25.0)) / 10.0);
                    temp_factor_sun = temp_factor_sun / (1.0 + exp(0.2 * ((CONST_TKFRZ + 15.0) - Tfoliage)));
                    temp_factor_sun = temp_factor_sun / (1.0 + exp(0.3 * (Tfoliage - (CONST_TKFRZ + 40.0))));
                    vcmax_sun = vcmax25 * nscaler_sun[i] * temp_factor_sun;
                    
                    double temp_factor_sha = pow(2.0, (Tfoliage - (CONST_TKFRZ + 25.0)) / 10.0);
                    temp_factor_sha = temp_factor_sha / (1.0 + exp(0.2 * ((CONST_TKFRZ + 15.0) - Tfoliage)));
                    temp_factor_sha = temp_factor_sha / (1.0 + exp(0.3 * (Tfoliage - (CONST_TKFRZ + 40.0))));
                    vcmax_sha = vcmax25 * nscaler_sha[i] * temp_factor_sha;
                }
                
                kp_sun = kp25 * nscaler_sun[i] * pow(2.0, (Tfoliage - (CONST_TKFRZ + 25.0)) / 10.0);
                kp_sha = kp25 * nscaler_sha[i] * pow(2.0, (Tfoliage - (CONST_TKFRZ + 25.0)) / 10.0);
                
                // 调用混合求解器计算Ci和gs
                double ceair = min(vp_over, esat_T);
                double rh_over = max((esat_T - ceair), 50.0) * 0.001;
                
                // 阳叶
                double theta_psii = 0.7;  // 经验曲率参数
                double r1 = 0.0, r2 = 0.0;
                double aquad, bquad, cquad;
                double qabs = 0.5 * (1.0 - param.PHOTO_FNPS) * aPAR_sun[i] * 4.6;
                aquad = theta_psii;
                bquad = -(qabs + jmax_sun);
                cquad = qabs * jmax_sun;
                solve_quadratic(aquad, bquad, cquad, &r1, &r2);
                double je_sun = min(r1, r2);
                
                // 阴叶
                qabs = 0.5 * (1.0 - param.PHOTO_FNPS) * aPAR_sha[i] * 4.6;
                bquad = -(qabs + jmax_sha);
                cquad = qabs * jmax_sha;
                solve_quadratic(aquad, bquad, cquad, &r1, &r2);
                double je_sha = min(r1, r2);
                // 初始猜测Ci和气孔导度，后续迭代更新
                if (veg_lib->Ctype == PHOTO_C3) {
                    ci_sun = 0.7 * atmosCO2; // 初始猜测Ci为大气CO2的70%
                    ci_sha = 0.7 * atmosCO2;
                }
                else {
                    ci_sun = 0.4 * atmosCO2; // C4植物初始猜测Ci为大气CO2的40%
                    ci_sha = 0.4 * atmosCO2;
                }
                // 计算ci和气孔导度
                hybrid_PHS(i, &ci_sun, &ci_sha,
                           mat_VEG, &bsun, &bsha,
                           je_sun, je_sha,
                           CP, KC, KO,
                           thm, gb_mol,
                           qsat_T, Qair_over,
                           pressure, air_density,
                           atmosCO2, atmosO2,
                           lmr_sun[i], lmr_sha[i],
                           rh_over,
                           vcmax_sun, vcmax_sha,
                           tpu_sun, tpu_sha,
                           kp_sun, kp_sha,
                           aPAR_sun[i], aPAR_sha[i],
                           &gs_mol_sun, &gs_mol_sha,
                           cell, soil_con,
                           veg_var, veg_lib);

                if (an_sun[i] < 0.0) {
                    gs_mol_sun = max(bsun * veg_lib->medlynint, 1.0);
                }
                if (an_sha[i] < 0.0) {
                    gs_mol_sha = max(bsha * veg_lib->medlynint, 1.0);
                }
                // 计算叶面CO2分压cs和最终ci
                // 阳叶
                cs_sun = atmosCO2 - 1.4 / gb_mol * an_sun[i] * pressure;
                cs_sun = max(cs_sun, param.PHOTO_MAXCS);
                
                ci_sun = atmosCO2 - veg_var->an_sun[i] * pressure *
                    (1.4 * gs_mol_sun + 1.6 * gb_mol) /
                    (gb_mol * gs_mol_sun);
                ci_sun = max(ci_sun, 1.0e-6);
                
                // 阴叶
                cs_sha = atmosCO2 - 1.4 / gb_mol * an_sha[i] * pressure;
                cs_sha = max(cs_sha, param.PHOTO_MAXCS);
                
                ci_sha = atmosCO2 - an_sha[i] * pressure *
                    (1.4 * gs_mol_sha + 1.6 * gb_mol) /
                    (gb_mol * gs_mol_sha);
                ci_sha = max(ci_sha, 1.0e-6);
                
                // ========== 转换为气孔阻力 ==========
                gs = gs_mol_sun / CF;
                Ra_sun[i] = min(1.0 / gs, param.PHOTO_RSMAX);
                
                gs = gs_mol_sha / CF;
                Ra_sha[i] = min(1.0 / gs, param.PHOTO_RSMAX);

                // Make sure iterative solution is correct
                if (gs_mol_sun < 0.0 || gs_mol_sha < 0.0) {
                    log_err("Negative stomatal conductance: gs_mol_sun = %.4f, gs_mol_sha = %.4f", gs_mol_sun, gs_mol_sha);
                }
                
                // ========== Ball-Berry 一致性校验 ==========
                // 阳叶
                hs = (gb_mol * ceair + gs_mol_sun * Qair_over) / ((gb_mol + gs_mol_sun) * Qair_over);
                
                veg_var->PhotoErr_sun = veg_lib->medlynslope * max(an_sun[i], 0.0) * hs / cs_sun *
                                pressure + max(bsun * veg_lib->medlynint, 1.0);
                
                // 阴叶
                hs = (gb_mol * ceair + gs_mol_sha * Qair_over) / ((gb_mol + gs_mol_sha) * Qair_over);
                
                veg_var->PhotoErr_sha = veg_lib->medlynslope * max(an_sha[i], 0.0) * hs / cs_sha *
                                pressure + max(bsha * veg_lib->medlynint, 1.0);
            }
        }
    }
    // 计算冠层阻力
    double laican_sun = 0.0;
    double gscan_sun = 0.0;
    double RS_sun = 0.0;
    double RS_sha = 0.0;
    for (i = 0; i < Ncanopy; i++) {
        gscan_sun += LAIsun_z[i] / (Ra_sun[i] + Ra_leaf);
        laican_sun += LAIsun_z[i];
    }
    if (laican_sun > 0.0) {
        RS_sun = laican_sun / gscan_sun - Ra_leaf;
    }
    else {
        RS_sun = 0.0;
    }
    double laican_sha = 0.0;
    double gscan_sha = 0.0;
    for (i = 0; i < Ncanopy; i++) {
        gscan_sha += LAIsha_z[i] / (Ra_sha[i] + Ra_leaf);
        laican_sha += LAIsha_z[i];
    }
    if (laican_sha > 0.0) {
        RS_sha = laican_sha / gscan_sha - Ra_leaf;
    }
    else {
        RS_sha = 0.0;
    }
    if (laican_sun + laican_sha > 0.0) {
        cell->transp_fact = bsun * (laican_sun / (laican_sun + laican_sha)) +
                            bsha * (laican_sha / (laican_sun + laican_sha));
    }
    else {
        cell->transp_fact = bsun;
    }
    veg_var->RS_sun = RS_sun;
    veg_var->RS_sha = RS_sha;

    return (0);
}

/******************************************************************************
* @brief   use a hybrid solver to find the root of the ci_func equation 
*          for sunlit and shaded leaves
******************************************************************************/
static int 
hybrid_PHS(size_t            iv,
           double           *x0sun, 
           double           *x0sha,
           double           *mat_VEG,
           double           *bsun, 
           double           *bsha,
           double            jesun, 
           double            jesha,
           double            CP,
           double            KC,
           double            KO,
           double            thm, 
           double            gb_mol,
           double            qsat_T, 
           double            Qair_over,
           double            pressure, 
           double            air_density,
           double            atmosCO2, 
           double            atmosO2,
           double            lmr_sun, 
           double            lmr_sha,
           double            rh_canopy,
           double            vcmax_sun,
           double            vcmax_sha,
           double            tpu_sun,
           double            tpu_sha,
           double            kp_sun,
           double            kp_sha,
           double            aPAR_sun,
           double            aPAR_sha,
           double           *gs_mol_sun, 
           double           *gs_mol_sha,
           cell_data_struct *cell,
           soil_con_struct  *soil_con,
           veg_var_struct   *veg_var,
           veg_lib_struct   *veg_lib)
{
    // 局部变量
    double x[4] = {0};
    double f0sun, f0sha;            // f(x0)残差
    double f1sun, f1sha;            // f(x1)残差
    double dxsun, dxsha;            // ci增量
    double dbsun, dbsha;            // bsun/bsha变化量
    double tolsun, tolsha;          // ci收敛容差 (Pa)
    double minf;                    // 最小残差记录
    double minxsun, minxsha;        // 最小残差对应的ci解
    double xsun, xsha;              // Brent方法返回的解
    // 参数常量
    const double toldb = 1e-2;      // bsun/bsha收敛容差
    const double eps = 1e-2;        // 相对精度
    const double eps1 = 1e-4;       // 绝对精度阈值
    size_t itmax = 3;               // 最大迭代次数
    
    // 初始化
    size_t i = 0;
    size_t iter1 = 0;
    size_t iter2 = 0;
    (*bsun) = 1.0;
    (*bsha) = 1.0;
    double x1sun = *x0sun;
    double x1sha = *x0sha;
    bool bflag = false;     // 是否重新计算水分胁迫
    double b0sun = -1.0;
    double b0sha = -1.0;
    double gs0sun = 0.0;
    double gs0sha = 0.0;
    double transp = 0.0;    // 蒸腾通量[m/s]

    // ========== 外层循环：更新水分胁迫因子 ==========
    while (1) {

        for (i = 0; i < 4; i++) {
            x[i] = mat_VEG[i];
        }

        iter1++;
        iter2 = 0;
        
        //x1sun = *x0sun;
        *x0sun = max(0.1, x1sun);
        x1sun = 0.99 * x1sun;
        
        //x1sha = *x0sha;
        *x0sha = max(0.1, x1sha);
        x1sha = 0.99 * x1sha;
        
        // 设置容差
        tolsun = fabs(x1sun) * eps;
        tolsha = fabs(x1sha) * eps;
        
        // 第一次ci_func调用
        ci_func_PHS(bflag, iv, *x0sun, *x0sha, &f0sun, &f0sha,
                    bsun, bsha, gs_mol_sun, gs_mol_sha, 
                    x, aPAR_sun, aPAR_sha, gs0sun, 
                    gs0sha, vcmax_sun, vcmax_sha,
                    tpu_sun, tpu_sha, kp_sun, kp_sha, 
                    CP, KC, KO, thm, gb_mol,
                    qsat_T, Qair_over, pressure, air_density,
                    jesun, jesha, atmosCO2, atmosO2,
                    lmr_sun, lmr_sha, rh_canopy,
                    cell, soil_con, veg_var, veg_lib);
        
        // 更新水分胁迫收敛检查变量
        dbsun = b0sun - *bsun;
        dbsha = b0sha - *bsha;
        b0sun = *bsun;
        b0sha = *bsha;
        bflag = false;
        
        // 第二次ci_func调用（计算f(x1)）
        ci_func_PHS(bflag, iv, x1sun, x1sha, &f1sun, &f1sha,
                    bsun, bsha, gs_mol_sun, gs_mol_sha, 
                    x, aPAR_sun, aPAR_sha, gs0sun, 
                    gs0sha, vcmax_sun, vcmax_sha,
                    tpu_sun, tpu_sha, kp_sun, kp_sha, 
                    CP, KC, KO, thm, gb_mol,
                    qsat_T, Qair_over, pressure, air_density,
                    jesun, jesha, atmosCO2, atmosO2,
                    lmr_sun, lmr_sha, rh_canopy,
                    cell, soil_con, veg_var, veg_lib);
        
        // ========== 内层循环：割线法求解ci ==========
        while (1) {
            // 检查是否已收敛
            if (fabs(f0sun) < eps1 && fabs(f0sha) < eps1) {
                x1sun = *x0sun;
                x1sha = *x0sha;
                break;
            }
            if (fabs(f1sun) < eps1 && fabs(f1sha) < eps1) {
                break;
            }
            
            iter2++;
            
            // 阳叶：割线法更新
            if (f1sun - f0sun == 0.0) {
                dxsun = 0.5 * (x1sun + *x0sun) - x1sun;
            } else {
                dxsun = -f1sun * (x1sun - *x0sun) / (f1sun - f0sun);
            }
            
            // 阴叶：割线法更新
            if (f1sha - f0sha == 0.0) {
                dxsha = 0.5 * (x1sha + *x0sha) - x1sha;
            } else {
                dxsha = -f1sha * (x1sha - *x0sha) / (f1sha - f0sha);
            }
            
            // 更新变量
            *x0sun = x1sun;
            x1sun = x1sun + dxsun;
            *x0sha = x1sha;
            x1sha = x1sha + dxsha;
            
            // 调用ci_func计算新的f值
            ci_func_PHS(bflag, iv, x1sun, x1sha, &f1sun, &f1sha,
                        bsun, bsha, gs_mol_sun, gs_mol_sha, 
                        x, aPAR_sun, aPAR_sha, gs0sun, 
                        gs0sha, vcmax_sun, vcmax_sha,
                        tpu_sun, tpu_sha, kp_sun, kp_sha, 
                        CP, KC, KO, thm, gb_mol,
                        qsat_T, Qair_over, pressure, air_density,
                        jesun, jesha, atmosCO2, atmosO2,
                        lmr_sun, lmr_sha, rh_canopy,
                        cell, soil_con, veg_var, veg_lib);
            
            // 检查增量收敛
            if (fabs(dxsun) < tolsun && fabs(dxsha) < tolsha) {
                *x0sun = x1sun;
                *x0sha = x1sha;
                break;
            }
            
            // 记录最优解（残差最小的点）
            if (iter2 == 1) {
                minf = fabs(f1sun + f1sha);
                minxsun = x1sun;
                minxsha = x1sha;
            } else {
                if (fabs(f1sun + f1sha) < minf) {
                    minf = fabs(f1sun + f1sha);
                    minxsun = x1sun;
                    minxsha = x1sha;
                }
            }
            
            // 检查函数值收敛
            if (fabs(f1sun) < eps1 && fabs(f1sha) < eps1) {
                break;
            }
            
            // 如果函数值异号（根被包围），切换到Brent方法
            if ((f1sun * f0sun < 0.0) && (f1sha * f0sha < 0.0)) {
                brent_PHS(iv, *x0sun, x1sun, f0sun, f1sun,
                          *x0sha, x1sha, f0sha, f1sha,
                          tolsun, x, aPAR_sun, aPAR_sha,
                          vcmax_sun, vcmax_sha,
                          tpu_sun, tpu_sha, kp_sun, kp_sha,
                          CP, KC, KO, thm, 
                          gb_mol, jesun, jesha, 
                          atmosCO2, atmosO2,
                          lmr_sun, lmr_sha,
                          rh_canopy, qsat_T, Qair_over,
                          pressure, air_density, 
                          &xsun, &xsha, bsun, bsha,
                          gs_mol_sun, gs_mol_sha,
                          cell, soil_con, veg_var, veg_lib);

                *x0sun = xsun;
                *x0sha = xsha;
                break;
            }
            
            // 最大迭代次数保护
            if (iter2 > itmax) {
                x1sun = minxsun;
                x1sha = minxsha;
                ci_func_PHS(bflag, iv, x1sun, x1sha, &f1sun, &f1sha,
                            bsun, bsha, gs_mol_sun, gs_mol_sha, 
                            x, aPAR_sun, aPAR_sha, gs0sun, 
                            gs0sha, vcmax_sun, vcmax_sha,
                            tpu_sun, tpu_sha, kp_sun, kp_sha, 
                            CP, KC, KO, thm, gb_mol,
                            qsat_T, Qair_over, pressure, air_density,
                            jesun, jesha, atmosCO2, atmosO2,
                            lmr_sun, lmr_sha, rh_canopy,
                            cell, soil_con, veg_var, veg_lib);
                break;
            }
        } // 内层循环结束
        
        // 更新无水分胁迫的气孔导度
        if (*bsun > 0.01) {
            gs0sun = *gs_mol_sun / *bsun;
        }
        if (*bsha > 0.01) {
            gs0sha = *gs_mol_sha / *bsha;
        }
        
        bflag = true;  // true，下次外层循环重新计算水分胁迫
        
        // 检查外层循环收敛
        if (fabs(dbsun) < toldb && fabs(dbsha) < toldb) {
            break;
        }
        
        // 最大迭代次数保护
        if (iter1 > itmax) {
            break;
        }
        
    }
    
    *x0sun = x1sun;
    *x0sha = x1sha;
    
    // 根据最终气孔导度更新植被水势
    getvegwp(x, gb_mol, &gs0sun, &gs0sha, 
             qsat_T, Qair_over, &transp,
             pressure, air_density, thm,
             cell, soil_con, veg_var, veg_lib);
    
    // 保存mat_VEG
    for (i = 0; i < 4; i++) {
        mat_VEG[i] = x[i];
    }
    
    // 确保蒸腾通量非负
    if (transp < 0.0) {
        transp = 0.0;
    }
    cell->transp = transp;

    return (0);
}

/******************************************************************************
* @brief   Use Brent's method to find the root of a single variable function 
*          ci_func, which is known to exist between x1 and x2. Performed for 
*          cisun and cisha.
******************************************************************************/
static int
brent_PHS(size_t            iv,
          double            x1sun, 
          double            x2sun, 
          double            f1sun, 
          double            f2sun, 
          double            x1sha, 
          double            x2sha, 
          double            f1sha, 
          double            f2sha,
          double            tol,
          double           *mat_VEG,
          double            aPAR_sun,
          double            aPAR_sha,
          double            vcmax_sun,
          double            vcmax_sha,
          double            tpu_sun, 
          double            tpu_sha,
          double            kp_sun, 
          double            kp_sha,
          double            CP, 
          double            KC, 
          double            KO,
          double            thm, 
          double            gb_mol,
          double            jesun, 
          double            jesha,
          double            atmosCO2, 
          double            atmosO2,
          double            lmr_sun, 
          double            lmr_sha,
          double            rh_canopy,
          double            qsat_T, 
          double            Qair_over,
          double            pressure, 
          double            air_density,
          double           *xsun,
          double           *xsha,
          double           *bsun, 
          double           *bsha,
          double           *gs_mol_sun, 
          double           *gs_mol_sha,
          cell_data_struct *cell,
          soil_con_struct  *soil_con,
          veg_var_struct   *veg_var,
          veg_lib_struct   *veg_lib)
{
    // 局部变量
    double gs0sun, gs0sha;              // 无水分胁迫的气孔导度副本
    
    // Brent方法变量（分别对应阳叶和阴叶）
    double a[2], b[2], c[2], d[2], e[2];    // 区间和插值变量
    double fa[2], fb[2], fc[2];             // 函数值
    double pv[2], qv[2], rv[2], sv[2];      // 反二次插值系数
    double tol1[2], xm[2];                  // 收敛容差和中点
    const size_t nphs = 2;                  // 晴叶(sun=0)和阴叶(sha=1)
    const size_t itmax = 20;                // 最大迭代次数
    const double eps = 1e-4;                // 相对误差容限
    bool bflag = false;                     // 是否重新计算水分胁迫
    
    size_t i, iter;
    
    // 初始化晴叶变量
    a[0] = x1sun;
    b[0] = x2sun;
    fa[0] = f1sun;
    fb[0] = f2sun;
    
    // 初始化阴叶变量
    a[1] = x1sha;
    b[1] = x2sha;
    fa[1] = f1sha;
    fb[1] = f2sha;
    
    // 检查根是否被包围（函数值必须异号）
    for (i = 0; i < nphs; i++) {
        if ((fa[i] > 0.0 && fb[i] > 0.0) || 
            (fa[i] < 0.0 && fb[i] < 0.0)) {
            log_err("brent_PHS: root must be bracketed for phase %zu (fa = %.4f, fb = %.4f)", 
                    i, fa[i], fb[i]);
        }
    }
    
    // 初始化c和fc为b和fb
    c[0] = b[0];
    c[1] = b[1];
    fc[0] = fb[0];
    fc[1] = fb[1];
    
    iter = 0;
    
    while (1) {
        if (iter >= itmax) {
            log_warn("brent_PHS: exceeding maximum iterations (%zu)", itmax);
            break;
        }
        iter++;
        
        for (i = 0; i < nphs; i++) {
            // 重新排列a, b, c，确保fb是最小的函数值
            if ((fb[i] > 0.0 && fc[i] > 0.0) || 
                (fb[i] < 0.0 && fc[i] < 0.0)) {
                c[i] = a[i];
                fc[i] = fa[i];
                d[i] = b[i] - a[i];
                e[i] = d[i];
            }
            
            if (fabs(fc[i]) < fabs(fb[i])) {
                a[i] = b[i];
                b[i] = c[i];
                c[i] = a[i];
                fa[i] = fb[i];
                fb[i] = fc[i];
                fc[i] = fa[i];
            }
        }
        
        // 收敛检查
        tol1[0] = 2.0 * eps * fabs(b[0]) + 0.5 * tol;
        tol1[1] = 2.0 * eps * fabs(b[1]) + 0.5 * tol;
        xm[0] = 0.5 * (c[0] - b[0]);
        xm[1] = 0.5 * (c[1] - b[1]);
        
        // 检查是否收敛（两个相位都要收敛）
        if ((fabs(xm[0]) <= tol1[0] || fb[0] == 0.0) &&
            (fabs(xm[1]) <= tol1[1] || fb[1] == 0.0)) {
            *xsun = b[0];
            *xsha = b[1];
            return (0);
        }
        
        for (i = 0; i < nphs; i++) {
            // 尝试反二次插值或割线法
            if (fabs(e[i]) >= tol1[i] && fabs(fa[i]) > fabs(fb[i])) {
                // 反二次插值
                sv[i] = fb[i] / fa[i];
                
                if (a[i] == c[i]) {
                    // 割线法退化为线性插值
                    pv[i] = 2.0 * xm[i] * sv[i];
                    qv[i] = 1.0 - sv[i];
                } 
                else {
                    // 完整反二次插值
                    qv[i] = fa[i] / fc[i];
                    rv[i] = fb[i] / fc[i];
                    pv[i] = sv[i] * (2.0 * xm[i] * qv[i] * (qv[i] - rv[i]) - 
                                            (b[i] - a[i]) * (rv[i] - 1.0));
                    qv[i] = (qv[i] - 1.0) * (rv[i] - 1.0) * (sv[i] - 1.0);
                }
                
                // 检查是否在边界内
                if (pv[i] > 0.0) {
                    qv[i] = -qv[i];
                }
                pv[i] = fabs(pv[i]);
                
                if (2.0 * pv[i] < min(3.0 * xm[i] * qv[i] - fabs(tol1[i] * qv[i]),
                                           fabs(e[i] * qv[i]))) {
                    // 接受插值结果
                    e[i] = d[i];
                    d[i] = pv[i] / qv[i];
                } else {
                    // 插值失败，使用二分法
                    d[i] = xm[i];
                    e[i] = d[i];
                }
            } else {
                // 区间收缩太慢，使用二分法
                d[i] = xm[i];
                e[i] = d[i];
            }
            
            // 更新a和fa（将当前b移到a位置）
            a[i] = b[i];
            fa[i] = fb[i];
            
            // 计算新的试探点
            if (fabs(d[i]) > tol1[i]) {
                b[i] += d[i];
            } else {
                if (xm[i] > 0.0) {
                    b[i] += tol1[i];
                } else {
                    b[i] -= tol1[i];
                }
            }
        }
        
        // 保存当前气孔导度作为无胁迫导度的副本
        gs0sun = *gs_mol_sun;
        gs0sha = *gs_mol_sha;
        
        // 调用ci_func_PHS计算新点的函数值
        ci_func_PHS(iv, bflag, b[0], b[1], 
                    &fb[0], &fb[1],
                    bsun, bsha, 
                    gs_mol_sun, gs_mol_sha,
                    mat_VEG, aPAR_sun, aPAR_sha,
                    gs0sun, gs0sha, 
                    vcmax_sun, vcmax_sha, 
                    tpu_sun, tpu_sha,
                    kp_sun, kp_sha, 
                    CP, KC, KO, thm,
                    gb_mol, qsat_T, 
                    Qair_over, pressure, 
                    air_density, jesun, jesha, 
                    atmosCO2, atmosO2, 
                    lmr_sun, lmr_sha,
                    rh_canopy, cell,
                    soil_con, 
                    veg_var, veg_lib);
        
        // 如果两个相位的函数值都为零，收敛
        if (fb[0] == 0.0 && fb[1] == 0.0) {
            break;
        }
    }
    
    // 达到最大迭代次数时输出警告
    if (iter >= itmax) {
        log_warn("brent_PHS: exceeding maximum iterations (%d)", itmax);
    }
    
    // 返回结果
    *xsun = b[0];
    *xsha = b[1];

    return (0);
}

/******************************************************************************
* @brief   evaluate the function: f(ci) = ci - (ca - (1.37rb + 1.65rs)) * patm * an 
*          for sunlit and shaded leaves
******************************************************************************/
static int
ci_func_PHS(bool              bflag,
            size_t            iv,
            double            cisun, 
            double            cisha,
            double           *fvalsun, 
            double           *fvalsha,
            double           *bsun, 
            double           *bsha,
            double           *gs_mol_sun, 
            double           *gs_mol_sha,
            double           *mat_VEG,
            double            aPAR_sun,
            double            aPAR_sha,
            double            gsminsun,
            double            gsminsha,
            double            vcmax_sun, 
            double            vcmax_sha,
            double            tpu_sun, 
            double            tpu_sha,
            double            kp_sun, 
            double            kp_sha,
            double            CP, 
            double            KC, 
            double            KO,
            double            thm, 
            double            gb_mol,
            double            qsat_T, 
            double            Qair_over,
            double            pressure, 
            double            air_density,
            double            jesun, 
            double            jesha,
            double            atmosCO2, 
            double            atmosO2,
            double            lmr_sun, 
            double            lmr_sha,
            double            rh_canopy,
            cell_data_struct *cell,
            soil_con_struct  *soil_con,
            veg_var_struct   *veg_var,
            veg_lib_struct   *veg_lib)
{
    // 初始化变量
    double ai;                  // 中间协同限制光合速率
    double cs_sun, cs_sha;      // 叶面CO₂分压 (Pa)
    double aquad, bquad, cquad; // 二次方程系数
    double r1 = 0.0, r2 = 0.0;              // 二次方程根
    double term;                // Medlyn模型中间变量
    double *an_sun = veg_var->an_sun;
    double *an_sha = veg_var->an_sha; // 净光合速率
    double *ac_sun = veg_var->ac_sun;
    double *ac_sha = veg_var->ac_sha; // Rubisco限制光合
    double *aj_sun = veg_var->aj_sun;
    double *aj_sha = veg_var->aj_sha; // RuBP限制光合
    double *ap_sun = veg_var->ap_sun;
    double *ap_sha = veg_var->ap_sha; // 产物限制光合
    double *ag_sun = veg_var->ag_sun;
    double *ag_sha = veg_var->ag_sha; // 协同限制总光合
    const double max_cs = 50000.0;    // 最大叶面CO₂分压 (Pa)
    const double theta_ip = 0.95; // AI-AP耦合系数
    double qe = 0.0; // Quantum efficiency (mol CO2 / mol photons) C3;
    if (veg_lib->Ctype == PHOTO_C4) {
        qe = 0.05;  // C4
    }
    double medlynslope = veg_lib->medlynslope;
    double medlynint = veg_lib->medlynint;
    double theta_cj = veg_lib->theta_cj; // AC-AJ耦合系数
    
    // 如果需要重新计算水分胁迫因子
    if (bflag) {
        calc_stress(bsun, bsha, mat_VEG, thm, gb_mol, 
                    qsat_T, Qair_over,
                    pressure, air_density, 
                    gsminsun, gsminsha,
                    cell, soil_con, veg_var, veg_lib);
    }
    
    // ========== 计算三种限制下的光合速率 ==========
    if (veg_lib->Ctype == PHOTO_C3) {
        // C3植物
        // Rubisco限制
        ac_sun[iv] = (*bsun) * vcmax_sun * max(cisun - CP, 0.0) / (cisun + KC * (1.0 + atmosO2 / KO));
        ac_sha[iv] = (*bsha) * vcmax_sha * max(cisha - CP, 0.0) / (cisha + KC * (1.0 + atmosO2 / KO));
        
        // RuBP限制
        aj_sun[iv] = jesun * max(cisun - CP, 0.0) / (4.0 * cisun + 8.0 * CP);
        aj_sha[iv] = jesha * max(cisha - CP, 0.0) / (4.0 * cisha + 8.0 * CP);
        
        // 产物限制
        ap_sun[iv] = 3.0 * tpu_sun;
        ap_sha[iv] = 3.0 * tpu_sha;
    } 
    else {
        // C4植物
        // Rubisco限制
        ac_sun[iv] = (*bsun) * vcmax_sun;
        ac_sha[iv] = (*bsha) * vcmax_sha;
        
        // RuBP限制（光响应）
        aj_sun[iv] = qe * aPAR_sun * 4.6;
        aj_sha[iv] = qe * aPAR_sha * 4.6;
        
        // PEP羧化酶限制
        ap_sun[iv] = kp_sun * max(cisun, 0.0) / pressure;
        ap_sha[iv] = kp_sha * max(cisha, 0.0) / pressure;
    }
    
    // ========== 协同限制计算总光合 ==========
    // 阳叶：先耦合AC和AJ
    aquad = theta_cj;
    bquad = -(ac_sun[iv] + aj_sun[iv]);
    cquad = ac_sun[iv] * aj_sun[iv];
    solve_quadratic(aquad, bquad, cquad, &r1, &r2);
    ai = min(r1, r2);
    
    // 再耦合AI和AP
    aquad = theta_ip;
    bquad = -(ai + ap_sun[iv]);
    cquad = ai * ap_sun[iv];
    solve_quadratic(aquad, bquad, cquad, &r1, &r2);
    ag_sun[iv] = max(0.0, min(r1, r2));
    
    // 阴叶
    aquad = theta_cj;
    bquad = -(ac_sha[iv] + aj_sha[iv]);
    cquad = ac_sha[iv] * aj_sha[iv];
    solve_quadratic(aquad, bquad, cquad, &r1, &r2);
    ai = min(r1, r2);
    
    aquad = theta_ip;
    bquad = -(ai + ap_sha[iv]);
    cquad = ai * ap_sha[iv];
    solve_quadratic(aquad, bquad, cquad, &r1, &r2);
    ag_sha[iv] = max(0.0, min(r1, r2));
    
    // ========== 净光合速率 ==========
    an_sun[iv] = ag_sun[iv] - (*bsun) * lmr_sun;
    an_sha[iv] = ag_sha[iv] - (*bsha) * lmr_sha;
    
    // ========== 负光合处理 ==========
    if (an_sun[iv] < 0.0) {
        *gs_mol_sun = medlynint;
        *gs_mol_sun = max((*bsun) * (*gs_mol_sun), 1.0);
        *fvalsun = 0.0;
    }
    
    if (an_sha[iv] < 0.0) {
        *gs_mol_sha = medlynint;
        *gs_mol_sha = max((*bsha) * (*gs_mol_sha), 1.0);
        *fvalsha = 0.0;
    }
    
    // 如果都为负，直接返回
    if (an_sun[iv] < 0.0 && an_sha[iv] < 0.0) {
        return (0);
    }
    
    // ========== 基于气孔模型计算导度（仅当an>=0时） ==========
    // 阳叶：计算叶面CO₂分压
    if (an_sun[iv] >= 0.0) {
        cs_sun = atmosCO2 - 1.4 / gb_mol * an_sun[iv] * pressure;
        cs_sun = max(cs_sun, max_cs);
    }
    
    // Medlyn模型
    if (an_sun[iv] >= 0.0) {
        term = 1.6 * an_sun[iv] / (cs_sun / pressure * 1.0e6);
        aquad = 1.0;
        bquad = -(2.0 * (medlynint * 1.0e-6 + term) + 
                    (medlynslope * term) * (medlynslope * term) / (gb_mol * 1.0e-6 * rh_canopy));
        cquad = medlynint * medlynint * 1.0e-12 +
                (2.0 * medlynint * 1.0e-6 + term * 
                (1.0 - medlynslope * medlynslope / rh_canopy)) * term;
        solve_quadratic(aquad, bquad, cquad, &r1, &r2);
        *gs_mol_sun = max(r1, r2) * 1.0e6;
    }
    
    // 阴叶
    if (an_sha[iv] >= 0.0) {
        cs_sha = atmosCO2 - 1.4 / gb_mol * an_sha[iv] * pressure;
        cs_sha = max(cs_sha, max_cs);
        
        term = 1.6 * an_sha[iv] / (cs_sha / pressure * 1.0e6);
        aquad = 1.0;
        bquad = -(2.0 * (medlynint * 1.0e-6 + term) + 
                    (medlynslope * term) * (medlynslope * term) / (gb_mol * 1.0e-6 * rh_canopy));
        cquad = medlynint * medlynint * 1.0e-12 +
                (2.0 * medlynint * 1.0e-6 + term * 
                (1.0 - medlynslope * medlynslope / rh_canopy)) * term;
        solve_quadratic(aquad, bquad, cquad, &r1, &r2);
        *gs_mol_sha = max(r1, r2) * 1.0e6;
    }
    
    // ========== 计算残差函数值 ==========
    if (an_sun[iv] >= 0.0) {
        if (*gs_mol_sun > 0.0) {
            *fvalsun = cisun - atmosCO2 + an_sun[iv] * pressure * 
                      (1.4 * (*gs_mol_sun) + 1.6 * gb_mol) / (gb_mol * (*gs_mol_sun));
        } else {
            *fvalsun = cisun - atmosCO2;
        }
    }
    
    if (an_sha[iv] >= 0.0) {
        if (*gs_mol_sha > 0.0) {
            *fvalsha = cisha - atmosCO2 + an_sha[iv] * pressure * 
                      (1.4 * (*gs_mol_sha) + 1.6 * gb_mol) / (gb_mol * (*gs_mol_sha));
        } else {
            *fvalsha = cisha - atmosCO2;
        }
    }

    return (0);
}

/******************************************************************************
* @brief   Calculate the transpiration stress using a plant hydraulics approach.
******************************************************************************/
static int
calc_stress(double           *bsun,
            double           *bsha,
            double           *mat_VEG,
            double            thm,
            double            gb_mol,
            double            qsat_T,
            double            Qair_over,
            double            pressure,
            double            air_density,
            double            gs_mol_sun,
            double            gs_mol_sha,
            cell_data_struct *cell,
            soil_con_struct  *soil_con,
            veg_var_struct   *veg_var,
            veg_lib_struct   *veg_lib)
{
    extern parameters_struct param;
    // 初始化输出变量
    size_t i, j;
    size_t iter;
    bool flag = false;
    bool night = false;
    (*bsun) = 1.0;
    (*bsha) = 1.0;
    double qflx_sun = 0.0; // Sunlit leaf transpiration [kg/m2/s]
    double qflx_sha = 0.0; // Shaded leaf transpiration [kg/m2/s]
    double dx[4] = {0}; // 水势更新量 [m]
    double mat_A[16] = {0}; // 雅可比矩阵
    double mat_RHS[4] = {0}; // 右侧项 [m/s]
    double matric50 = veg_lib->matric50; // 50%失水点的水势[m]
    double LAI_sun = veg_var->LAI_sun;
    double LAI_sha = veg_var->LAI_sha;

    // 夜间处理：如果阳叶水势为正，说明植物处于夜间状态，使用阴叶水势作为阳叶水势的近似值
    if (mat_VEG[0] > 0.0) {
        night = true;
        mat_VEG[0] = mat_VEG[1];
    }
    else {
        night = false;
    }
    // 复制以避免重写原始导度值
    double gs0sun = gs_mol_sun;
    double gs0sha = gs_mol_sha;
    
    /* 计算蒸腾需求（未受胁迫的潜在蒸腾）*/
    bool CALC_TRANSP = true;
    get_qflx(CALC_TRANSP, gb_mol,
             qsat_T, Qair_over,
             pressure, air_density, 
             thm, &gs0sun, 
             &gs0sha, &qflx_sun,
             &qflx_sha, veg_var);
    
    // 检查是否存在足够的叶面积和正的蒸腾需求
    if ((LAI_sun > MIN_TOL_LAI || LAI_sha > MIN_TOL_LAI) &&
        (qflx_sun > 0.0 || qflx_sha > 0.0)) {

        iter = 0;
        flag = false;
        // newton's method solves for matching fluxes through the spac
        do {

            iter++;
            // 计算通量残差
            spacF(mat_VEG, mat_A, mat_RHS, 
                  qflx_sun, qflx_sha, cell, 
                  soil_con, veg_var, veg_lib);
            double sum = 0.0;
            for (i = 0; i < 4; i++) {
                sum += mat_RHS[i] * mat_RHS[i];
            }
            double f_norm = sqrt(sum);
            
            // 检查通量是否平衡
            if (f_norm < param.TOL_A * (qflx_sun + qflx_sha)) {
                flag = false;
                break;
            }
            
            // 检查是否超过最大迭代次数
            if (iter > param.MAX_ITER_MOST) {
                flag = true;
                log_warn("calc_stress: SPAC solver failed to converge after %zu iterations, "
                         "fallback to algebraic method", iter);
                break;
            }
            
            // 根据叶面积情况计算dx
            if (LAI_sun > MIN_TOL_LAI && LAI_sha > MIN_TOL_LAI) {
                int ipiv[4] = {0};
                int info = LAPACKE_dgesv(LAPACK_COL_MAJOR, 
                                         4, 1, mat_A, 4, ipiv, mat_RHS, 4);

                if (info != 0) {
                    flag = true;
                    log_warn("calc_stress: LAPACK solver failed to converge after %zu iterations, "
                                "fallback to algebraic method", iter);
                    break;
                }
                for (j = 0; j < 4; j++) {
                    dx[j] = mat_RHS[j];
                }
            }
            else {              
                // 根据哪个叶面积为零来调整计算
                int ipiv[3] = {0};
                double A_3x3[9] = {0};
                double B_3x3[3] = {0};
                if (LAI_sha > MIN_TOL_LAI) {
                    // 阳叶LAI=0，求解[sha, xyl, root]
                    for (i = 0; i < 3; i++) {
                        for (j = 0; j < 3; j++) {
                            A_3x3[i+j*3] = mat_A[(1 + i) + (1 + j) * 4];
                        }
                        B_3x3[i] = mat_RHS[1 + i];
                    }
                    
                    // 使用LAPACK求解线性系统 A_3x3 * x = B_3x3
                    int info = LAPACKE_dgesv(LAPACK_COL_MAJOR, 3, 1, A_3x3, 3, ipiv, B_3x3, 3);

                    // 检查求解是否成功
                    if (info != 0) {
                        flag = true;
                        log_warn("calc_stress: LAPACK solver failed to converge after %zu iterations, "
                                 "fallback to algebraic method", iter);
                        break;
                    }

                    // 将解映射回4x1的dx
                    dx[0] = 0.0;
                    dx[1] = B_3x3[0];
                    dx[2] = B_3x3[1];
                    dx[3] = B_3x3[2];
                } 
                else {
                    // 构建简化的3x3系统: [sun, xyl, root]
                    int idx_map[3] = {0, 2, 3};
                    for (j = 0; j < 3; j++) {
                        for (i = 0; i < 3; i++) {
                            A_3x3[i+j*3] = mat_A[idx_map[i] + idx_map[j] * 4];
                        }
                        B_3x3[j] = mat_RHS[idx_map[j]];
                    }

                    // 使用LAPACK求解线性系统 A_3x3 * x = B_3x3
                    int info = LAPACKE_dgesv(LAPACK_COL_MAJOR, 3, 1, A_3x3, 3, ipiv, B_3x3, 3);
                    
                    // 检查求解是否成功
                    if (info != 0) {
                        flag = true;
                        log_warn("calc_stress: LAPACK solver failed to converge after %zu iterations, "
                                 "fallback to algebraic method", iter);
                        break;
                    }
                    dx[0] = B_3x3[0];
                    dx[1] = 0.0;
                    dx[2] = B_3x3[1];
                    dx[3] = B_3x3[2];
                }
            }
            
            // 限制步长
            double max_dx = fabs(dx[0]);
            for (j = 1; j < 4; j++) {
                if (fabs(dx[j]) > max_dx) {
                    max_dx = fabs(dx[j]);
                }
            }
            
            if (max_dx > 50.0) {
                double scale = 50.0 / max_dx;
                for (j = 0; j < 4; j++) {
                    dx[j] *= scale;
                }
            }
            
            // 更新水势
            if (LAI_sun > MIN_TOL_LAI && LAI_sha > MIN_TOL_LAI) {
                for (j = 0; j < 4; j++) {
                    mat_VEG[j] += dx[j];
                }
            } 
            else if (LAI_sha > MIN_TOL_LAI) {
                for (j = 0; j < 4; j++) {
                    mat_VEG[j] += dx[j];
                }
                mat_VEG[0] = mat_VEG[2];
            } 
            else {
                /* laisun > 0, laisha == 0 */
                mat_VEG[0] += dx[0];
                mat_VEG[2] += dx[2];
                mat_VEG[3] += dx[3];
                mat_VEG[1] = mat_VEG[2];
            }
            
            /* 检查水势变化是否足够小 */
            sum = 0.0;
            for (j = 0; j < 4; j++) {
                sum += dx[j] * dx[j];
            }
            double dx_norm = sqrt(sum);
            if (dx_norm < 1.0e-12) {
                break;
            }
            
            // 强制保证SPAC梯度朝向大气
            if (mat_VEG[2] > mat_VEG[3]) {
                mat_VEG[2] = mat_VEG[3];
            }
            if (mat_VEG[0] > mat_VEG[2]) {
                mat_VEG[0] = mat_VEG[2];
            }
            if (mat_VEG[1] > mat_VEG[2]) {
                mat_VEG[1] = mat_VEG[2];
            }
        } while (1);
        
    } else {
        flag = true; // 蒸腾通量为零
    }
    
    // 根据求解结果计算胁迫系数
    double qsun, qsha;
    double transp = 0.0;
    if (flag) {
        // 代数求解
        getvegwp(mat_VEG, gb_mol, &gs0sun, &gs0sha, 
                 qsat_T, Qair_over, &transp, 
                 pressure, air_density, thm, 
                 cell, soil_con, veg_var, veg_lib);

        *bsun = plc(mat_VEG[0], matric50);
        *bsha = plc(mat_VEG[1], matric50);
    } 
    else {
        // 计算衰减后的实际通量
        qsun = qflx_sun * plc(mat_VEG[0], matric50);
        qsha = qflx_sha * plc(mat_VEG[1], matric50);
        
        // 反推受胁迫的气孔导度
        CALC_TRANSP = false;
        get_qflx(CALC_TRANSP, gb_mol, 
                 qsat_T, Qair_over, 
                 pressure, air_density, 
                 thm, &gs0sun, 
                 &gs0sha, &qsun,
                 &qsha, veg_var);
        
        if (qflx_sun > 0.0) {
            *bsun = gs0sun / gs_mol_sun;
        } 
        else {
            *bsun = plc(mat_VEG[0], matric50);
        }
        
        if (qflx_sha > 0.0) {
            *bsha = gs0sha / gs_mol_sha;
        } 
        else {
            *bsha = plc(mat_VEG[1], matric50);
        }
    }
    
    // 对极小的胁迫系数进行截断
    if (*bsun < 0.01) {
        *bsun = 0.0;
    }
    if (*bsha < 0.01) {
        *bsha = 0.0;
    }
    
    // 夜间处理
    if (night) {
        gs0sun = (*bsun) * gs_mol_sun;
        gs0sha = (*bsha) * gs_mol_sha;
        getvegwp(mat_VEG, gb_mol, &gs0sun, &gs0sha, 
                 qsat_T, Qair_over, &transp,
                 pressure, air_density, thm, 
                 cell, soil_con, veg_var, veg_lib);

        if (transp < 0.0) {
            transp = 0.0;
        }
        cell->transp = transp;
    }

    return (0);
}

/******************************************************************************
* @brief   Plant hydraulic stress auxiliary functions.
******************************************************************************/
static int
spacF(double           *mat_VEG,
      double           *mat_A,
      double           *mat_RHS,
      double            qflx_sun, 
      double            qflx_sha,
      cell_data_struct *cell, 
      soil_con_struct  *soil_con, 
      veg_var_struct   *veg_var,
      veg_lib_struct   *veg_lib)
{
    // 局部变量
    double temp;               /* 临时变量，用于交换 f(sun) 和 f(sha) */
    double k_leaf_sun;         /* 阳叶导度 [m/s] */
    double k_leaf_sha;         /* 阴叶导度 [m/s] */
    double k_xyl;              /* 木质部导度 [m/s] */
    double k_root_soil;        /* 根-土壤导度 */
    double root_soil_res;      /* 根-土壤水势差累加 */
    double Canopy_Upper = veg_lib->Canopy_Upper;
    double matric50 = veg_lib->matric50;
    double kcano_max = veg_lib->kcano_max;
    double kmax_sun = kcano_max;
    double kmax_sha = kcano_max;
    double kmax_xyl = kcano_max;
    double *zc_soil = soil_con->zc_soil;
    double *matric = cell->matric;
    double *hksr_int = cell->hksr_int;
    double SAI = veg_var->SAI;
    double LAI_sun = veg_var->LAI_sun;
    double LAI_sha = veg_var->LAI_sha;
    size_t i, j;
    size_t Nroot = cell->Nroot;
    double grav2[MAX_SOILS] = {0};

    // 计算重力势
    double grav1 = Canopy_Upper;
    for (i = 0; i < Nroot; i++) {
        grav2[i] = zc_soil[i];
    }

    // 计算土壤相关项的累加
    k_root_soil = 0.0;
    root_soil_res = 0.0;
    for (j = 0; j < Nroot; j++) {
        k_root_soil += hksr_int[j];
        root_soil_res += hksr_int[j] * (mat_VEG[3] + grav2[j] - matric[j]);
    }

    // 计算各段的导度衰减函数
    double fsto1 = plc(mat_VEG[0], matric50);
    double fsto2 = plc(mat_VEG[1], matric50);
    double fx    = plc(mat_VEG[2], matric50);
    double fr    = plc(mat_VEG[3], matric50);
    // 计算各段的导数
    double dfsto1 = d1plc(mat_VEG[0], matric50);
    double dfsto2 = d1plc(mat_VEG[1], matric50);
    double dfx    = d1plc(mat_VEG[2], matric50);
    double dfr    = d1plc(mat_VEG[3], matric50);

    // 计算各段的实际导度
    k_leaf_sun = LAI_sun * kmax_sun * fx;
    k_leaf_sha = LAI_sha * kmax_sha * fx;
    k_xyl      = SAI * kmax_xyl / Canopy_Upper * fr;
    // 构建雅可比矩阵A
    mat_A[0] = -LAI_sun * kmax_sun * fx - qflx_sun * dfsto1;
    mat_A[1] = 0.0;                      
    mat_A[2] = LAI_sun * kmax_sun * fx;
    mat_A[3] = 0.0;
    mat_A[4] = 0.0;                                            
    mat_A[5] = -LAI_sha * kmax_sha * fx - qflx_sha * dfsto2;
    mat_A[6] = LAI_sha * kmax_sha * fx;
    mat_A[7] = 0.0;
    mat_A[8] = LAI_sun * kmax_sun * dfx * (mat_VEG[2] - mat_VEG[0]) +
               LAI_sun * kmax_sun * fx;
    mat_A[9] = LAI_sha * kmax_sha * dfx * (mat_VEG[2] - mat_VEG[1]) +                   
               LAI_sha * kmax_sha * fx;
    mat_A[10] = -LAI_sun * kmax_sun * dfx * (mat_VEG[2] - mat_VEG[0]) -               
                LAI_sun * kmax_sun * fx -
                LAI_sha * kmax_sha * dfx * (mat_VEG[2] - mat_VEG[1]) -
                LAI_sha * kmax_sha * fx -
                SAI * kmax_xyl / Canopy_Upper * fr;
    mat_A[11] = SAI * kmax_xyl / Canopy_Upper * fr;
    mat_A[12] = 0.0;                                                              
    mat_A[13] = 0.0;                                                                  
    mat_A[14] = SAI * kmax_xyl / Canopy_Upper * dfr * (mat_VEG[3] - mat_VEG[2] - grav1) +
                SAI * kmax_xyl / Canopy_Upper * fr;
    mat_A[15] = -SAI * kmax_xyl / Canopy_Upper * fr -                                
                 SAI * kmax_xyl / Canopy_Upper * dfr * 
                (mat_VEG[3] - mat_VEG[2] - grav1) - k_root_soil;
    
    // 构建右侧项RHS
    mat_RHS[0] = qflx_sun * fsto1 - k_leaf_sun * (mat_VEG[2] - mat_VEG[0]);
    
    // 阴叶节点
    mat_RHS[1] = qflx_sha * fsto2 - k_leaf_sha * (mat_VEG[2] - mat_VEG[1]);
    mat_RHS[2] = k_leaf_sun * (mat_VEG[2] - mat_VEG[0]) +
                 k_leaf_sha * (mat_VEG[2] - mat_VEG[1]) -
                 k_xyl * (mat_VEG[3] - mat_VEG[2] - grav1);
    
    mat_RHS[3] = k_xyl * (mat_VEG[3] - mat_VEG[2] - grav1) +
                 root_soil_res;
    
    /* --- 特殊情况处理：阴叶LAI接近零 --- */
    if (LAI_sha < MIN_TOL_LAI) {
        temp = mat_RHS[0];
        mat_RHS[0] = mat_RHS[1];
        mat_RHS[1] = temp;
    }

    return (0);
}

/******************************************************************************
* @brief   Calculates transpiration and returns corresponding vegwp.
******************************************************************************/
static int
getvegwp(double           *mat_VEG, 
         double            gb_mol, 
         double           *gs_mol_sun, 
         double           *gs_mol_sha,
         double            qsat_T, 
         double            Qair_over, 
         double           *transp,
         double            pressure,
         double            air_density,
         double            thm,
         cell_data_struct *cell, 
         soil_con_struct  *soil_con,
         veg_var_struct   *veg_var,
         veg_lib_struct   *veg_lib)
{
    /* 局部变量 */
    size_t i, j;
    size_t Nroot = cell->Nroot;
    double qflx_sun, qflx_sha;     /* 蒸腾通量 [m/s] */
    double fx;                     /* 木质部到叶的最大导度比例 [-] */
    double fr;                     /* 根到木质部的最大导度比例 [-] */
    double k_soil_root;            /* 土壤-根导度总和 */
    double soil_root_pot;          /* 导度加权土壤水势总和 */
    double *zc_soil = soil_con->zc_soil;
    double *matric = cell->matric;
    double LAI_sun = veg_var->LAI_sun;
    double LAI_sha = veg_var->LAI_sha;
    double Canopy_Upper = veg_lib->Canopy_Upper;
    double matric50 = veg_lib->matric50;
    double kcano_max = veg_lib->kcano_max;
    double *hksr_int = cell->hksr_int;
    double SAI = veg_var->SAI;
    double kmax_sun = kcano_max;
    double kmax_sha = kcano_max;
    double kmax_root = kcano_max;
    double grav2[MAX_SOILS] = {0};

    // 计算重力势
    double grav1 = Canopy_Upper;
    for (i = 0; i < Nroot; i++) {
        grav2[i] = zc_soil[i];
    }
    
    bool CALC_TRANSP = true;
    get_qflx(CALC_TRANSP, gb_mol, 
             qsat_T, Qair_over, 
             pressure, air_density, 
             thm, gs_mol_sun, 
             gs_mol_sha, &qflx_sun,
             &qflx_sha, veg_var);
    
    // 计算土壤-根导度总和
    k_soil_root = 0.0;
    soil_root_pot = 0.0;
    for (j = 0; j < Nroot; j++) {
        k_soil_root += hksr_int[j];
        soil_root_pot += hksr_int[j] * (matric[j] - grav2[j]);
    }
    
    if (fabs(k_soil_root) < 1.0e-15) {
        /* 无有效土壤导度，使用简单平均 */
        mat_VEG[3] = 0.0;
        for (j = 0; j < Nroot; j++) {
            mat_VEG[3] += (matric[j] - grav2[j]);
        }
        mat_VEG[3] /= (double) Nroot;
    }
    else {
        /* 考虑蒸腾拉力的根水势 */
        mat_VEG[3] = (soil_root_pot - qflx_sun - qflx_sha) / k_soil_root;
    }
    
    /* 计算根部导度衰减 */
    fr = plc(mat_VEG[3], matric50);
    
    if ((SAI > 0.0) && (fr > 0.0)) {
        /* 存在茎干且导度不为零，考虑水流阻力 */
        double k_root_eff = fr * kmax_root / Canopy_Upper * SAI;
        mat_VEG[2] = mat_VEG[3] - grav1 - (qflx_sun + qflx_sha) / k_root_eff;
    } 
    else {
        // 无茎干或完全栓塞，仅考虑重力
        mat_VEG[2] = mat_VEG[3] - grav1;
    }
    
    /* 计算木质部导度衰减 */
    fx = plc(mat_VEG[2], matric50);
    
    // 计算阴叶水势
    if ((LAI_sha > 0.0) && (fx > 0.0)) {
        double k_sha_eff = fx * kmax_sha * LAI_sha;
        mat_VEG[1] = mat_VEG[2] - qflx_sha / k_sha_eff;
    } 
    else {
        mat_VEG[1] = mat_VEG[2];
    }
    
    // 计算阳叶水势
    if ((LAI_sun > 0.0) && (fx > 0.0)) {
        double k_sun_eff = fx * kmax_sun * LAI_sun;
        mat_VEG[0] = mat_VEG[2] - qflx_sun / k_sun_eff;
    } 
    else {
        mat_VEG[0] = mat_VEG[2];
    }
    
    (*transp) = 0.0;
    for (j = 0; j < Nroot; j++) {
        (*transp) += hksr_int[j] * (matric[j] - mat_VEG[3] - grav2[j]);
    }

    return (0);
}

/******************************************************************************
* @brief   Calculate sunlit and shaded transpiration using gb_mol and gs_mol
******************************************************************************/
static int 
get_qflx(bool            CALC_TRANSP,
         double          gb_mol,
         double          qsat_T, 
         double          Qair_over,
         double          pressure, 
         double          air_density, 
         double          thm,
         double         *gs_mol_sun, 
         double         *gs_mol_sha,
         double         *qflx_sun,
         double         *qflx_sha,
         veg_var_struct *veg_var)
{
    /* 局部变量 */
    double rppdry_sun;    // 阳叶潜在蒸发通过蒸腾的比例 [-]
    double rppdry_sha;    // 阴叶潜在蒸发通过蒸腾的比例 [-]
    double dryFrac = veg_var->dryFrac;
    double NetLAI = veg_var->NetLAI;
    double NetSAI = veg_var->NetSAI;
    double LAI_sun = veg_var->LAI_sun;
    double LAI_sha = veg_var->LAI_sha;
    // 计算转换因子
    double CF = pressure / (CONST_RGAS * thm) * 1.0e6;
    // 计算叶片总热导度 [m/s]
    double wtl = (NetLAI + NetSAI) * gb_mol;
    // potential latent energy flux [m/s]
    double efpot = air_density * wtl * (qsat_T - Qair_over) / CONST_RHOFW;
    
    if (CALC_TRANSP) {
        if ((efpot > 0.0) && (NetLAI > 0.0)) {
            // 计算阳叶蒸腾
            if (*gs_mol_sun > 0.0) {
                rppdry_sun = dryFrac / gb_mol * 
                             (LAI_sun / (1.0 / gb_mol + 1.0 / (*gs_mol_sun))) / 
                             NetLAI;
                *qflx_sun = efpot * rppdry_sun / CF;
            } else {
                *qflx_sun = 0.0;
            }
            // 计算阴叶蒸腾
            if (*gs_mol_sha > 0.0) {
                rppdry_sha = dryFrac / gb_mol * 
                             (LAI_sha / (1.0 / gb_mol + 1.0 / (*gs_mol_sha))) / 
                             NetLAI;
                *qflx_sha = efpot * rppdry_sha / CF;
            } else {
                *qflx_sha = 0.0;
            }
            
        } else {
            // 潜在通量为负或没有叶片
            *qflx_sun = 0.0;
            *qflx_sha = 0.0;
        }
        
    } 
    else {    
        // 反推阳叶气孔导度
        if (*qflx_sun > 0.0) {
            double denominator = efpot * dryFrac * LAI_sun - (*qflx_sun) * CF * NetLAI;
            if (fabs(denominator) > 1.0e-15) {
                *gs_mol_sun = gb_mol * (*qflx_sun) * CF * NetLAI / denominator;
                // 确保导度为非负
                if (*gs_mol_sun < 0.0) {
                    (*gs_mol_sun) = 0.0;
                }
            } 
            else {
                (*gs_mol_sun) = 0.0;
            }
        } 
        else {
            (*gs_mol_sun) = 0.0;
        }
        
        // 反推阴叶气孔导度
        if (*qflx_sha > 0.0) {
            double denominator = efpot * dryFrac * LAI_sha - (*qflx_sha) * CF * NetLAI;
            if (fabs(denominator) > 1.0e-15) {
                *gs_mol_sha = gb_mol * (*qflx_sha) * CF * NetLAI / denominator;

                if (*gs_mol_sha < 0.0) {
                    (*gs_mol_sha) = 0.0;
                }
            } 
            else {
                (*gs_mol_sha) = 0.0;
            }
        } 
        else {
            (*gs_mol_sha) = 0.0;
        }
    }

    return (0);
}

/******************************************************************************
* @brief   Plant hydraulic stress private functions.
******************************************************************************/
static double ft(double leaf_T, double ha)
{
    return exp(ha / (CONST_RGAS * (CONST_TKFRZ + 25.0)) * 
                    (1.0 - (CONST_TKFRZ + 25.0) / leaf_T));
}

/******************************************************************************
* @brief   Plant hydraulic stress private functions.
******************************************************************************/
static double fth(double leaf_T, double hd, double se, double scalef)
{
    return scalef / (1.0 + exp((-hd + se * leaf_T) / (CONST_RGAS * leaf_T)));
}

/******************************************************************************
* @brief   Plant hydraulic stress private functions.
******************************************************************************/
static double fth25(double hd, double se)
{
    return 1.0 + exp((-hd + se * (CONST_TKFRZ + 25.0)) / 
                    (CONST_RGAS * (CONST_TKFRZ + 25.0)));
}

/******************************************************************************
* @brief   Solve the quadratic equation ax² + bx + c = 0 
*          and return the two real roots.
******************************************************************************/
static int 
solve_quadratic(double a, double b, double c, double *r1, double *r2) 
{
    double delta = b * b - 4.0 * a * c;
    if (delta < 0.0) {
        // 复数根情况返回实部
        *r1 = -b / (2.0 * a);
        *r2 = *r1;
    } else {
        double sqrt_delta = sqrt(delta);
        *r1 = (-b - sqrt_delta) / (2.0 * a);
        *r2 = (-b + sqrt_delta) / (2.0 * a);
    }

    return (0);
}

/******************************************************************************
* @brief   Plant hydraulic stress auxiliary functions.
******************************************************************************/
static double plc(double matric, double matric_50)
{
    extern parameters_struct param;
    double plc_val = 1.0;
    plc_val = pow(2.0, -pow(matric / matric_50, param.PHOTO_CK));
    if (plc_val < 0.005) {
        plc_val = 0.0;
    }
    return (plc_val);
}
/******************************************************************************
* @brief   Plant hydraulic stress auxiliary functions.
******************************************************************************/
static double d1plc(double matric, double matric_50)
{
    extern parameters_struct param; 
    double ratio_pow = pow(matric / matric_50, param.PHOTO_CK);
    double plc_val = pow(2.0, -ratio_pow);
    if (plc_val < 0.005 || matric == 0.0) {
        return 0.0;
    }
    double dplc_dmatric = -param.PHOTO_CK * log(2.0) * plc_val * ratio_pow / matric;
    return (dplc_dmatric);
}