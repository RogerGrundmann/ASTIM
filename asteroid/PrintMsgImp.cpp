#include "cImpactModel.h"

using namespace std;

void cImpactModel::print_welcome_msg(){
    if(verbose){
        cout << endl << "  solution scheme by Runge-Kutta of 4. order for the solution for 2. order differential equations" << endl;
        cout << "  set of the governing equations:" << endl << endl;
        cout << "  dro/dt + u * drodr + v/r * dro/dthe + w/(r * sin(theta)) * dro/dphi  + (ro0 + ro) * (du/dr + 1/r * dv/dthe + 1/(r * sin(theta)) * dw/dphi) + (ro0 + ro) * (2 * u/r + v/(r * tan(theta))) = 0" << endl; 
        cout << "  dt/dt + u * dt/dr + v/r * dt/dthe + w/(r * sin(theta)) * dt/dphi + (uw - vw * cot(the))/r = 0" << endl << endl << endl;
        cout << "  du/dt + u * du/dr + v/r * du/dthe + w/(r * sin(theta)) * du/dphi - (v² + w²)/r            = - a²/(ro0 + ro) * dro/dr" << endl;
        cout << "  dv/dt + u * dv/dr + v/r * dv/dthe + w/(r * sin(theta)) * dv/dphi + (uv - w² * cot(the))/r = - a²/(r * (ro0 + ro)) * dro/dthe" << endl;
        cout << "  dw/dt + u * dw/dr + v/r * dw/dthe + w/(r * sin(theta)) * dw/dphi + (uw - vw * cot(the))/r = - a²/(r * sin( theta) * (ro0 + ro)) * dro/dphi" << endl << endl << endl;
        cout << "  dc/dt + u * dc/dr + v/r * dc/dthe + w/(r * sin(theta)) * dc/dphi + (uw - vw * cot(the))/r = 0" << endl << endl << endl;
        cout << "  splitting one 2. order DE into two 1. order DEs, approach given for the u-velocity component:" << endl << endl;
        cout << "  d²u/dt² + K_du * du/dt + fu = 0" << endl;
        cout << "  zu = du/dt = f1(t, u, zu) ... dzu = d²u/dt² = - K_du * u - fu = f2(t, u, zu)" << endl << endl << endl;

        has_welcome_msg_printed = true;
    }
    return;
}
/*
*
*/
void cImpactModel::initMsg(){
    cout.precision(4);
    cout.setf(ios::fixed);
    cout << endl << endl;
    cout << "      >>>>>>>>>>>>>>>>>>>>>>>>>>>>>    3D    <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << endl;
    cout << "      3D Yucatan iterational process" << endl;
    cout << "      time slice in million years     Ma = " << Ma << endl;
    cout << endl << " ***** step sizes in the Runge-Kutta solution procedure ***** " << endl;
    cout << "       timestep = " << dt << "   radial step = " << dr << "   lateral step = " 
        << dthe << "   longitudinal step = " << dphi << endl;
    cout << endl << " ***** iterations in the time dependent process of the flow properties ***** " << endl;
    cout << "       time dependent process          n = " << n << "   nm = " << nm << endl;
    cout << endl;
    cout << " ***** iterations in the printing process ***** " << endl;
    cout << "       print process   n_print = " << n_print << "   n_print_max = " << n_print_max 
        << "   panorama = " << panorama << "   panorama_max = " << panorama_max;
    cout << endl;
    cout << " ***** real time in seconds and propagated real distance in meters ***** " << endl;
    cout << "       time = " << time_step << " s" << "   distance = " << space_step << " m" << endl;
    cout << endl << endl;
    return;
}
/*
*
*/
void cImpactModel::print_Intro(){
    cout.precision(0);
    cout.setf(ios::fixed);
    cout << "\n\n";
    cout << "  Radiale Druckberechnung\n";
    cout << "\n\n";
    cout << "            ";
    cout << "Radiusposition\n\n";
    cout << "          ";
    for(int i = 1; i < im; i++){
        cout <<  i << "       ";
    }
    cout.precision(2);
    cout.setf(ios::fixed);
    cout << "\n\n";
    cout << "            ";
    cout << "Radius-Schritte in i-Richtung\n\n";
    cout << "           ";
    for(int i = 0; i < im; i++){
        cout << rad.z [i] << "    ";
    }
    cout.precision(0);
    cout.setf(ios::fixed);
    cout << "\n\n";
    cout << "            ";
    cout << "Theta-Schritte in j-Richtung\n\n";
    cout << "           ";
    for(int j = 0; j < jm; j++){
        cout << the.z [j] * 180.0/M_PI << "    ";
    }
    cout << "\n\n";
    cout << "            ";
    cout << "Phi-Schritte in k-Richtung\n\n";
    cout << "           ";
    for(int k = 0; k < km; k++){
        cout << phi.z [k] * 180.0/M_PI << "    ";
    }
    cout << "\n\n\n\n" ;
    cout << "  Zeitschritte liegen übereinander in " << nm;
    cout << "  theta-phi-r-Zeit-Blöcken (i-j-k-n).\n\n";
    cout << "  r = i-Richtung besteht aus " << im;
    cout << "  theta-phi-Blöcken (j-k).\n\n";
    n = n + 1;
    cout << "  phi = k-Richtung nach unten laufend --------- (Zeit-Block = " << n << " ) \n\n\n";
}
/*
*
*/
 void cImpactModel::print_Data(){
    cout.precision(4);
    cout.setf(ios::fixed);

    for(int i = 0; i < im; i++){
        cout << "  theta = j-Richtung ======>  Zeit = " << time << "   Zeit-Block = " << n << "  r-Ebene = " << i+1 << endl;
        cout << endl;
        for(int k = 0; k < km; k++){
            for(int j = 0; j < jm; j++){
                cout << r.x[i][j][k] << "  ";
            }
            cout << "\n";
        }
        cout << "\n\n";
    }

    cout << "\n";
    return;
}
/*
*
*/ 
void cImpactModel::printMinMax(){
    string str_max_density = " max 3D r_imp ", 
        str_min_density = " min 3D r_imp ", str_unit_density = " kg/m³";
    searchMinMax_3D(str_max_density, str_min_density, 
        str_unit_density, r, h, r_0);

    string str_max_temperature = " max 3D temperature ",
        str_min_temperature = " min 3D temperature ", str_unit_temperature = " °C";
    searchMinMax_3D(str_max_temperature, str_min_temperature,
        str_unit_temperature, t, h, t_0);

    string str_max_p_stat = " max 3D p_stat ", 
        str_min_p_stat = " min 3D p_stat ", str_unit_p_stat = " hPa";
    searchMinMax_3D(str_max_p_stat, str_min_p_stat, 
        str_unit_p_stat, p_stat, h, 1.0);

    string str_max_rho = " max 3D rho ",
        str_min_rho = " min 3D rho ", str_unit_rho = " kg/m³";
    // p_0 in cImpactDefaults is stored in hPa but used as Pa in initTemperatureData,
    // so the underlying rho field is ~100× too small. Compensate at print time only.
    // With use_true_density rho is in kg/m³ already.
    searchMinMax_3D(str_max_rho, str_min_rho,
        str_unit_rho, rho, h, use_true_density ? 1.0 : 100.0);

    string str_max_pressure = " max 3D p_imp ", 
        str_min_pressure = " min 3D p_imp ", str_unit_pressure = " MPa";
    searchMinMax_3D(str_max_pressure, str_min_pressure, 
        str_unit_pressure, p, h, 1.0);

    string str_max_dust = " max 3D dust ", 
        str_min_dust = " min 3D dust ", str_unit_dust = " kg/m³";
    searchMinMax_3D(str_max_dust, str_min_dust, 
        str_unit_dust, c, h, c_0_land);

    string str_max_u = " max 3D u ", str_min_u
        = " min 3D u ", str_unit_u = "m/s";
    searchMinMax_3D(str_max_u, str_min_u, 
        str_unit_u, u, h, a_0);

    string str_max_v = " max 3D v ", str_min_v 
        = " min 3D v ", str_unit_v = "m/s";
    searchMinMax_3D(str_max_v, str_min_v, 
        str_unit_v, v, h, a_0);

    string str_max_w = " max 3D w ", str_min_w
        = " min 3D w ", str_unit_w = "m/s";
    searchMinMax_3D(str_max_w, str_min_w, 
        str_unit_w, w, h, a_0);

    string str_max_u_atm = " max 3D u_atm ", str_min_u_atm
        = " min 3D u_atm ", str_unit_u_atm = "m/s";
    searchMinMax_3D(str_max_u_atm, str_min_u_atm,
        str_unit_u_atm, u, h, a_0);

    string str_max_v_atm = " max 3D v_atm ", str_min_v_atm
        = " min 3D v_atm ", str_unit_v_atm = "m/s";
    searchMinMax_3D(str_max_v_atm, str_min_v_atm,
        str_unit_v_atm, v, h, a_0);

    string str_max_w_atm = " max 3D w_atm ", str_min_w_atm
        = " min 3D w_atm ", str_unit_w_atm = "m/s";
    searchMinMax_3D(str_max_w_atm, str_min_w_atm,
        str_unit_w_atm, w, h, a_0);

    string str_max_velocity = " max 3D velocity ", str_min_velocity
        = " min 3D velocity ", str_unit_velocity = "m/s";
    searchMinMax_3D(str_max_velocity, str_min_velocity,
        str_unit_velocity, velocity, h, a_0);

    string str_max_speed_sound = " max 3D speed_sound ", str_min_speed_sound 
        = " min 3D speed_sound ", str_unit_speed_sound = "m/s";
    searchMinMax_3D(str_max_speed_sound, str_min_speed_sound, 
        str_unit_speed_sound, speed_sound, h, 1.0);

    string str_max_Ma = " max 3D Ma ", str_min_Ma 
        = " min 3D Ma ", str_unit_Ma = "./.";
    searchMinMax_3D(str_max_Ma, str_min_Ma, 
        str_unit_Ma, Mach, h, 1.0);



    // Non-dim → SI conversion factors for time-derivative fields:
    //   z*_phys = (scale * a_0 / L_atm) * z*_nd
    // because t_nd is in units of L_atm/a_0.
    const double inv_t_char = a_0 / L_atm;            // 1/s
    const double zr_to_si = r_0       * inv_t_char;   // kg/(m³·s)
    const double zt_to_si = t_0       * inv_t_char;   // K/s
    const double zc_to_si = c_0_land  * inv_t_char;   // kg/(m³·s)
    const double zv_to_si = a_0       * inv_t_char;   // m/s² (= a_0²/L_atm)

    string str_max_zr = " max 3D zr ",
        str_min_zr = " min 3D zr ", str_unit_zr = " kg/m³s";
    searchMinMax_3D(str_max_zr, str_min_zr,
        str_unit_zr, zr, h, zr_to_si);

    string str_max_zt = " max 3D zt ",
        str_min_zt = " min 3D zt ", str_unit_zt = " K/s";
    searchMinMax_3D(str_max_zt, str_min_zt,
        str_unit_zt, zt, h, zt_to_si);

    string str_max_zc = " max 3D zc ",
        str_min_zc = " min 3D zc ", str_unit_zc = " kg/m³s";
    searchMinMax_3D(str_max_zc, str_min_zc,
        str_unit_zc, zc, h, zc_to_si);

    string str_max_zu = " max 3D zu ", str_min_zu
        = " min 3D zu ", str_unit_zu = "m/s²";
    searchMinMax_3D(str_max_zu, str_min_zu,
        str_unit_zu, zu, h, zv_to_si);

    string str_max_zv = " max 3D zv ", str_min_zv
        = " min 3D zv ", str_unit_zv = "m/s²";
    searchMinMax_3D(str_max_zv, str_min_zv,
        str_unit_zv, zv, h, zv_to_si);

    string str_max_zw = " max 3D zw ", str_min_zw
        = " min 3D zw ", str_unit_zw = "m/s²";
    searchMinMax_3D(str_max_zw, str_min_zw,
        str_unit_zw, zw, h, zv_to_si);

    // Continuity-equation residual: ∂ρ/∂t + ∇·(ρv) in non-dim form.
    // Physical units kg/(m³·s); scale factor matches zr.
    string str_max_residuum = " max 3D residuum ", str_min_residuum
        = " min 3D residuum ", str_unit_residuum = " kg/m³s";
    searchMinMax_3D(str_max_residuum, str_min_residuum,
        str_unit_residuum, residuum, h, zr_to_si);

    return;
}
/*
*
*/
void cImpactModel::searchMinMax_3D(string &name_maxValue, string &name_minValue, 
    string &name_unitValue, Array &value, Array &h, double coeff){
    int imax, jmax, kmax, imin, jmin, kmin;
    int imax_level, imin_level, jmax_deg, kmax_deg, jmin_deg, kmin_deg;
    double maxValue, minValue;
    string heading_1, heading_2;
    string level, deg_north, deg_south, deg_west, deg_east, deg_lat_max, deg_lon_max, deg_lat_min, deg_lon_min;
    level = "m";
    deg_north = "°N";
    deg_south = "°S";
    deg_west = "°W";
    deg_east = "°E";
    heading_1 = " printout of maximum and minimum values of properties at their locations: latitude, longitude, level";
    heading_2 = " results based on three dimensional considerations of the problem";
    maxValue = 0.0;
    imax = 0;
    jmax = 0;
    kmax = 0;
    imin = 0;
    jmin = 0;
    kmin = 0;

    #pragma omp parallel for
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            for(int i = 0; i < im; i++){
                if(value.x[i][j][k] > maxValue){
                    maxValue = value.x[i][j][k];
                    imax = i;
                    jmax = j;
                    kmax = k;
                }
            }
        }
    }

    minValue = maxValue;

    #pragma omp parallel for
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            for(int i = 0; i < im; i++){
                if(value.x[i][j][k] < minValue){
                    minValue = value.x[i][j][k];
                    imin = i;
                    jmin = j;
                    kmin = k;
                }
            }
        }
    }

    imax_level = imax * L_atm/(double)(im-1);
    imin_level = imin * L_atm/(double)(im-1);
//    maximum latitude and longitude units recalculated
    if(jmax <= 90){
        jmax_deg = 90 - jmax;
        deg_lat_max = deg_north;
    }
    if(jmax > 90){
        jmax_deg = jmax - 90;
        deg_lat_max = deg_south;
    }
    if(kmax <= 180){
        kmax_deg = kmax;
        deg_lon_max = deg_east;
    }
    if(kmax > 180){
        kmax_deg = 360 - kmax;
        deg_lon_max = deg_west;
    }
//    minimum latitude and longitude units recalculated
    if(jmin <= 90){
        jmin_deg = 90 - jmin;
        deg_lat_min = deg_north;
    }
    if(jmin > 90){
        jmin_deg = jmin - 90;
        deg_lat_min = deg_south;
    }
    if(kmin <= 180){
        kmin_deg = kmin;
        deg_lon_min = deg_east;
    }
    if(kmin > 180){
        kmin_deg = 360 - kmin;
        deg_lon_min = deg_west;
    }

    cout.precision(6);

    // Section headings before the first row of each block.
    if(name_maxValue == " max 3D density "
        || name_maxValue == " max 3D zr "
        || name_maxValue == " max 3D residuum "){
        cout << endl << heading_1 << endl << heading_2 << endl << endl;
    }

    // Apply the caller's dimensionalization factor unconditionally so adding a
    // new field never silently prints non-dim values. Temperature also needs
    // a Kelvin → °C shift.
    maxValue = maxValue * coeff;
    minValue = minValue * coeff;
    if(name_maxValue == " max 3D temperature "){
        maxValue -= 273.15;
        minValue -= 273.15;
    }


        cout << setiosflags(ios::left) << setw(26) << setfill('.') 
            << name_maxValue << " = " << resetiosflags(ios::left) 
            << setw(12) << fixed << setfill(' ') << maxValue 
            << setw(6) << name_unitValue << setw(5) << jmax_deg 
            << setw(3) << deg_lat_max << setw(4) << kmax_deg 
            << setw(3) << deg_lon_max << setw(6) << imax_level 
            << setw(2) << level << "          " << setiosflags(ios::left) 
            << setw(26) << setfill('.') << name_minValue << " = "
            << resetiosflags(ios::left) << setw(12) << fixed 
            << setfill(' ') << minValue << setw(6) << name_unitValue 
            << setw(5) << jmin_deg << setw(3) << deg_lat_min 
            << setw(4) << kmin_deg << setw(3) << deg_lon_min  
            << setw(6) << imin_level << setw(2) << level << endl;
    return;
}
/*
*
*/
void cImpactModel::steadyQuery(){
    int i_residuum, j_residuum, k_residuum, i_r, j_r, k_r, i_u, j_u, k_u, 
        i_v, j_v, k_v, i_w, j_w, k_w, i_c, j_c, k_c, i_zr, j_zr, k_zr, 
        i_zu, j_zu, k_zu, i_zv, j_zv, k_zv, i_zw, j_zw, k_zw, i_zc, j_zc, k_zc;
    int i_loc, j_loc, k_loc, i_loc_level, j_loc_deg, k_loc_deg;
    double Value;
    double min_residuum = 0.0;
    double max_residuum = 0.0;
    double min_r = 0.0;
    double max_r = 0.0;
    double min_c = 0.0;
    double max_c = 0.0;
    double min_u = 0.0;
    double max_u = 0.0;
    double min_v = 0.0;
    double max_v = 0.0;
    double min_w = 0.0;
    double max_w = 0.0;
    double min_zr = 0.0;
    double max_zr = 0.0;
    double min_zu = 0.0;
    double max_zu = 0.0;
    double min_zv = 0.0;
    double max_zv = 0.0;
    double min_zw = 0.0;
    double max_zw = 0.0;
    double min_zc = 0.0;
    double max_zc = 0.0;
    string name_Value;
    string level, deg_north, deg_south, deg_west, deg_east, deg_lat, deg_lon, heading;

    #pragma omp parallel for
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < km; k++){
                max_residuum = fabs(residuum.x[i][j][k]);
                if(max_residuum >= min_residuum){
                    min_residuum = max_residuum;
                    i_residuum = i;
                    j_residuum = j;
                    k_residuum = k;
                }
                max_r = fabs(r.x[i][j][k] - rn.x[i][j][k]);
                if(max_r >= min_r){
                    min_r = max_r;
                    i_r = i;
                    j_r = j;
                    k_r = k;
                }
                max_c = fabs(c.x[i][j][k] - cn.x[i][j][k]);
                if(max_c >= min_c){
                    min_c = max_c;
                    i_c = i;
                    j_c = j;
                    k_c = k;
                }
                max_u = fabs(u.x[i][j][k] - un.x[i][j][k]);
                if(max_u >= min_u){
                    min_u = max_u;
                    i_u = i;
                    j_u = j;
                    k_u = k;
                }
                max_v = fabs(v.x[i][j][k] - vn.x[i][j][k]);
                if(max_v >= min_v){
                    min_v = max_v;
                    i_v = i;
                    j_v = j;
                    k_v = k;
                }
                max_w = fabs(w.x[i][j][k] - wn.x[i][j][k]);
                if(max_w >= min_w){
                    min_w = max_w;
                    i_w = i;
                    j_w = j;
                    k_w = k;
                }
                max_zr = fabs(zr.x[i][j][k] - zrn.x[i][j][k]);
                if(max_zr >= min_zr){
                    min_zr = max_zr;
                    i_zr = i;
                    j_zr = j;
                    k_zr = k;
                }
                max_zu = fabs(zu.x[i][j][k] - zun.x[i][j][k]);
                if(max_zu >= min_zu){
                    min_zu = max_zu;
                    i_zu = i;
                    j_zu = j;
                    k_zu = k;
                }
                max_zv = fabs(zv.x[i][j][k] - zvn.x[i][j][k]);
                if(max_zv >= min_zv){
                    min_zv = max_zv;
                    i_zv = i;
                    j_zv = j;
                    k_zv = k;
                }
                max_zw = fabs(zw.x[i][j][k] - zwn.x[i][j][k]);
                if(max_zw >= min_zw){
                    min_zw = max_zw;
                    i_zw = i;
                    j_zw = j;
                    k_zw = k;
                }
                max_zc = fabs(zc.x[i][j][k] - zcn.x[i][j][k]);
                if(max_zc >= min_zc){
                    min_zc = max_zc;
                    i_zc = i;
                    j_zc = j;
                    k_zc = k;
                }
            }
        }
    }

    cout.precision(10);
    cout.setf(ios::fixed);
// printout of maximum and minimum absolute and relative errors of the computed values at their locations while iterating
    heading = " 3D iterational process for the distribution of the initial density and the velociy componebts, maximum absolute errors at the locations: level, latitude, longitude";
    cout << endl << endl << heading << endl << endl;
    level = "m";
    deg_north = "°N";
    deg_south = "°S";
    deg_west = "°W";
    deg_east = "°E";
    int choice = {1};
    preparation:
    switch(choice){
        case 1 :    cout << " residuum of the continuity equation:" << endl << endl;
                        name_Value = " dres: Continouity equation ";
                        Value = min_residuum;
                        i_loc = i_residuum;
                        j_loc = j_residuum;
                        k_loc = k_residuum;
                        break;
        case 2 :    cout << endl;
                        cout << " absolute errors of the final initial flow properties:" << endl << endl;
                        name_Value = " dr: Euler equation ";
                        Value = min_r;
                        i_loc = i_r;
                        j_loc = j_r;
                        k_loc = k_r;
                        break;
        case 3 :    name_Value = " du: Euler equation ";
                        Value = min_u;
                        i_loc = i_u;
                        j_loc = j_u;
                        k_loc = k_u;
                        break;
        case 4 :    name_Value = " dv: Euler equation ";
                        Value = min_v;
                        i_loc = i_v;
                        j_loc = j_v;
                        k_loc = k_v;
                        break;
        case 5 :    name_Value = " dw: Euler equation ";
                        Value = min_w;
                        i_loc = i_w;
                        j_loc = j_w;
                        k_loc = k_w;
                        break;
        case 6 :    name_Value = " dc: dust equation ";
                        Value = min_c;
                        i_loc = i_c;
                        j_loc = j_c;
                        k_loc = k_c;
                        break;
        case 7 :    cout << endl;
                        cout << " 1. order derivative in the Runge-Kutta scheme:" << endl << endl;
                        name_Value = " dzr: Derivative Euler ";
                        Value = min_zr;
                        i_loc = i_zr;
                        j_loc = j_zr;
                        k_loc = k_zr;
                        break;
        case 8 :    name_Value = " dzu: Derivative Euler ";
                        Value = min_zu;
                        i_loc = i_zu;
                        j_loc = j_zu;
                        k_loc = k_zu;
                        break;
        case 9 :    name_Value = " dzv: Derivative Euler ";
                        Value = min_zv;
                        i_loc = i_zv;
                        j_loc = j_zv;
                        k_loc = k_zv;
                        break;
        case 10 :    name_Value = " dzw: Derivative Euler ";
                        Value = min_zw;
                        i_loc = i_zw;
                        j_loc = j_zw;
                        k_loc = k_zw;
                        break;
        case 11 :    name_Value = " dzc: Derivative dust ";
                        Value = min_zc;
                        i_loc = i_zc;
                        j_loc = j_zc;
                        k_loc = k_zc;
                        break;
        default :     cout << choice << "error in iterationPrintout_3D member function in class Accuracy" << endl;
    }
                        i_loc_level = i_loc * int(L_atm)/(im-1);
                        if(j_loc <= 90){
                            j_loc_deg = 90 - j_loc;
                            deg_lat = deg_north;
                        }
                        if(j_loc > 90){
                            j_loc_deg = j_loc - 90;
                            deg_lat = deg_south;
                        }
                        if(k_loc <= 180){
                            k_loc_deg = k_loc;
                            deg_lon = deg_east;
                        }
                        if(k_loc > 180){
                            k_loc_deg = 360 - k_loc;
                            deg_lon = deg_east;
                        }
    cout << setiosflags(ios::left) << setw(36) << setfill('.') << name_Value << " = " << resetiosflags(ios::left) << setw(12) << fixed << setfill(' ') << Value << setw(5) << j_loc_deg << setw(3) << deg_lat << setw(4) << k_loc_deg << setw(3) << deg_lon << setw(6) << i_loc_level << setw(2) << level << endl;
    choice++;
    if(choice <= 11) goto preparation;
    cout << endl << endl;
    return;
}

