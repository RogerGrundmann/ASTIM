#include <sstream>
#include <algorithm>
#include <vector>

#include <Utils.h>

using namespace AtomUtils;

std::ofstream& AtomUtils::get_logger(){
    static std::ofstream o("atom_log.txt", std::ofstream::out);
    return o;
}

HemisphereCoords AtomUtils::convert_coords(double lon, double lat){
    HemisphereCoords ret;
    if ( lat > 90 ){
        ret.lat = lat - 90;
        ret.north_or_south = "°S";
    }else{
        ret.lat = 90 - lat;
        ret.north_or_south = "°N";
    }

    if ( lon > 180 ){
        ret.lon = 360 - lon;
        ret.east_or_west = "°W";
    }else{
        ret.lon = lon;
        ret.east_or_west = "°E";
    }
    return ret;
}

/*
* [-180, 180] to [0, 360]
*/
int AtomUtils::lon_2_index(double lon){
    if(lon<0)
        return int(round(360+lon));
    else
        return int(round(lon));
}
/*
* [-90, 90] to [0, 180]
*/
int AtomUtils::lat_2_index(double lat){
    return int(round(90-lat));
}

//change data coordinate system from -180° _ 0° _ +180° to 0°- 360°
void AtomUtils::move_data(double* data, int len){
    for(int i=0; i<len/2; i++){
        std::iter_swap(data+i, data+len/2+i);
    }
    data[len-1] = data[0];
}

void AtomUtils::move_data(std::vector<int>& data, int len){   
    for(int i=0; i<len/2; i++){
        std::iter_swap(data.begin()+i, data.begin()+len/2+i);
    }
    data[len-1] = data[0];
}

//the size of arrays must be the same with the size of new_arrays
//the values in the new_arrays will be assigned to coeff * old_values
void AtomUtils::move_data_to_new_arrays(int im, int jm, int km, double coeff, 
    std::vector<Array*>& arrays, std::vector<Array*>& new_arrays){
    assert(arrays.size() == new_arrays.size());
    for ( int i = 0; i < im; i++ ){
        move_data_to_new_arrays(jm, km, coeff, arrays, new_arrays, i);
    }
}


void AtomUtils::move_data_to_new_arrays(int jm, int km, double coeff, std::vector<Array*>& arrays, 
                               std::vector<Array*>& new_arrays, int i){
    assert(arrays.size() == new_arrays.size());
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++ ){
            for(std::size_t n=0; n<arrays.size(); n++){
                new_arrays[n]->x[ i ][ j ][ k ] = coeff * arrays[n]->x[ i ][ j ][ k ];
            }
        }
    }
}


std::tuple<double, int, int, int>
AtomUtils::max_diff(int im, int jm, int km, const Array &a1, const Array &a2){
    std::tuple<double, int, int, int> ret;
    for ( int i = 0; i < im; i++ ){
        for ( int j = 0; j < jm; j++ ){
            for ( int k = 0; k < km; k++ ){
                double tmp = fabs ( a1.x[ i ][ j ][ k ] - a2.x[ i ][ j ][ k ] );
                if(tmp > std::get<0>(ret)){
                    std::get<0>(ret) = tmp;
                    std::get<1>(ret) = i;
                    std::get<2>(ret) = j;
                    std::get<3>(ret) = k;
                }
            }
        }
    }
    return ret;
}


double AtomUtils::C_Dalton(double coeff_Dalton, double u_0, double v, double w){
    // variation of the heat transfer coefficient in Dalton's evaporation law, parabola
    // air velocity measured 2m above sea level
    // for v_max = 10 m/s, but coeff_Dalton is function of v, should be included
    // Geiger ( 1961 ) by > Zmarsly, Kuttler, Pethe in mm/( h * hPa ), p. 133
    double v_max = 10.;  // Geiger ( 1961 ) by Zmarsly, Kuttler, Pethe in m/s, p. 133
                       // for the modern world the global precipitation is 10% higher than evaporation
    double vel_magnitude = sqrt(v * v + w * w) * u_0;
    return sqrt(coeff_Dalton * coeff_Dalton / v_max * vel_magnitude);  // result in mm/h
}


void AtomUtils::read_IC(const string& fn, double** a, int jm, int km){
    ifstream ifs(fn);
    if(!ifs.is_open()){
        cerr << "ERROR: unable to open " << fn << "\n";
        abort();
    }
    double lat, lon, d;
    for(int k=0; k < km && !ifs.eof(); k++){
        for(int j=0; j < jm; j++){
            ifs >> lat >> lon >> d;
            a[ j ][ k ] = d;
        }
    }
}


void AtomUtils::smooth_steps(int k, int im, int jm, Array &value){
    double coeff = .5;
    std::vector<std::vector<double> > inter(im, std::vector<double>(jm, 0));
    for(int i = 0; i < im ; i++){
        for(int j = 0; j < jm; j++){
            inter[i][j] = value.x[i][j][k];
        }
    }
    for(int i = 1; i < im-1 ; i++){
        for(int j = 1; j < jm-1; j++){
            value.x[i][j][k] = ( coeff * inter[i][j] 
                + ( 1. - coeff ) * ( inter[i+1][j] 
                + inter[i-1][j] + inter[i][j+1] 
                + inter[i][j-1] ) / 4. );
        } 
    }
}


void AtomUtils::smooth_tropopause(int jm, std::vector<double> &value){
    double coeff = .5;
    std::vector<double>inter(jm, 0);
    for(int j = 0; j < jm; j++){
        inter[j] = value[j];
    }
//    for(int j = 1; j < jm-1; j++){
//        value[j] = ( coeff * inter[j] + ( 1. - coeff ) 
//            * ( inter[j+1] + inter[j-1] ) / 2. );
    for(int j = 2; j < jm-2; j++){
        value[j] = ( coeff * inter[j] + ( 1. - coeff ) 
            * ( inter[j+1] + inter[j-1] + inter[j+2] + inter[j-2] ) / 4. );
    } 
}


double AtomUtils::simpson(int n1, int n2, double dstep, Array_1D &value){
        double sum_even=0, sum_odd=0;
        if(n2 % 2 == 0){
            for(int i = n1 + 1; i < n2; i+=2){sum_odd += 4*value.z[i];}
            for(int i = n1 + 2; i < n2; i+=2){sum_even += 2*value.z[i];}
        }else cout << "       n2    must be an even number to use the Simpson integration method" << endl;
    return dstep/3 * (value.z[n1] + sum_odd + sum_even + value.z[n2]); // Simpson Rule integration
}


double AtomUtils::trapezoidal(int n1, int n2, double dstep, Array_1D &value){
        double sum=0;
        for(int i = n1+1; i < n2; i++){sum += 2*value.z[i];}
        return dstep/2 * (value.z[n1] + sum + value.z[n2]);  // Trapezoidal Rule integration
}


double AtomUtils::rectangular(int n1, int n2, double dstep, Array_1D &value){
        double sum = 0;
        for(int i = n1; i <= n2; i++){sum += value.z[i];}
        return dstep * sum;  // Rectangular Rule integration
}


void AtomUtils::load_map_from_file(const std::string& fn, std::map<float, float>& m){
    std::string line;
    std::ifstream f(fn);
    if(!f.is_open()){
        std::cout << "error occurred while opening file: "<< fn << std::endl;
    }
    float key=0, val=0;
    while(getline(f, line)){
        if(line.find("#")==0) continue;
        std::stringstream(line) >> key >> val;
        m.insert(std::pair<float,float>(key, val));
        //std::cout << key <<"  " << val << std::endl;
    }
}


// ============================================================================
// Ripple filter of order 2m in flux form, along phi, theta, r in turn:
//     f += strength / 4^m * (-1)^(m-1) * delta^(2m) f
// A wave of L cells is damped by strength * sin(pi/L)^(2m) per pass. Order 2 is the
// 1-2-1 filter, which widens any shape by strength/2 cells^2 per pass; the higher
// orders leave the width alone. To limit overshoots at sharp edges (1 % at order 4, 3 % at
// order 6 remain after 100 passes over a block), a flux that would
// run up the gradient is set to zero (Xue 2000, Mon. Wea. Rev. 128, 2853). What
// leaves one cell enters the next; no flux through rock (1), poles, ground and lid.
// phi is periodic, k = km-1 repeats k = 0.
// ============================================================================
void AtomUtils::filter_ripples(Array& field, const Array& rock, int order, double strength)
{
    const int m = order / 2;
    double coeff = (m % 2) ? strength : -strength;
    for (int q = 0; q < m; ++q) coeff *= 0.25;

    const int im = field.im, jm = field.jm, km = field.km;
    const int len[3] = {im, jm, km - 1};

    for (int dir = 2; dir >= 0; --dir) {
        const int n  = len[dir];
        const int na = (dir == 0) ? jm : im;
        const int nb = (dir == 2) ? jm : km;

        #pragma omp parallel
        {
            std::vector<double> f(n), d(n), g(n);               // cells; g[a]: face between a and a+1
            std::vector<char> open(n);

            #pragma omp for collapse(2) schedule(static)
            for (int a = 0; a < na; ++a) {
                for (int b = 0; b < nb; ++b) {
                    auto cell = [&](double*** x, int s) -> double& {
                        return dir == 2 ? x[a][b][s] : dir == 1 ? x[a][s][b] : x[s][a][b];
                    };
                    for (int s = 0; s < n; ++s) d[s] = f[s] = cell(field.x, s);
                    for (int s = 0; s < n; ++s) {
                        const bool wall = (s == n-1 && dir != 2);
                        open[s] = !wall && cell(rock.x, s) != 1.0 && cell(rock.x, (s+1) % n) != 1.0;
                    }
                    auto faces = [&]{
                        for (int s = 0; s < n; ++s) g[s] = open[s] ? d[(s+1) % n] - d[s] : 0.0;
                    };
                    faces();
                    for (int q = 1; q < m; ++q) {
                        for (int s = 0; s < n; ++s) d[s] = g[s] - g[(s-1+n) % n];
                        faces();
                    }
                    for (int s = 0; s < n; ++s) {
                        g[s] *= coeff;
                        if (g[s] * (f[(s+1) % n] - f[s]) < 0.0) g[s] = 0.0;
                    }
                    for (int s = 0; s < n; ++s)
                        cell(field.x, s) = f[s] + g[s] - g[(s-1+n) % n];
                    if (dir == 2) field.x[a][b][km-1] = field.x[a][b][0];
                }
            }
        }
    }
}


// ============================================================================
// Shapiro (1-2-1) wiggle-damping filter — Array (3-D) overload
// ============================================================================
void AtomUtils::damp_wiggles(Array& field,
                              const std::vector<std::vector<int>>* i_surface,
                              bool along_i, bool along_j, bool along_k,
                              double strength,
                              int passes)
{
    const int im = field.im;
    const int jm = field.jm;
    const int km = field.km;
    const double coeff = strength * 0.25;

    auto in_fluid = [&](int i, int j, int k) -> bool {
        if (!i_surface) return true;
        return i >= std::max((*i_surface)[j][k], 0);
    };

    std::vector<double> tmp(im * jm * km);
    auto idx = [&](int i, int j, int k) { return i * jm * km + j * km + k; };

    for (int pass = 0; pass < passes; ++pass) {

        // --- along k (longitude, periodic) ---
        if (along_k) {
            for (int i = 0; i < im; ++i)
                for (int j = 0; j < jm; ++j)
                    for (int k = 0; k < km; ++k)
                        tmp[idx(i,j,k)] = field.x[i][j][k];

            #pragma omp parallel for collapse(2) schedule(static)
            for (int i = 0; i < im; ++i) {
                for (int j = 0; j < jm; ++j) {
                    for (int k = 0; k < km; ++k) {
                        if (!in_fluid(i, j, k)) continue;
                        const int km1 = (k - 1 + km) % km;
                        const int kp1 = (k + 1)      % km;
                        const double v_km1 = in_fluid(i, j, km1) ? tmp[idx(i,j,km1)] : tmp[idx(i,j,k)];
                        const double v_kp1 = in_fluid(i, j, kp1) ? tmp[idx(i,j,kp1)] : tmp[idx(i,j,k)];
                        field.x[i][j][k] = tmp[idx(i,j,k)]
                            + coeff * (v_km1 - 2.0 * tmp[idx(i,j,k)] + v_kp1);
                    }
                }
            }
        }

        // --- along j (latitude, clamped at poles) ---
        if (along_j) {
            for (int i = 0; i < im; ++i)
                for (int j = 0; j < jm; ++j)
                    for (int k = 0; k < km; ++k)
                        tmp[idx(i,j,k)] = field.x[i][j][k];

            #pragma omp parallel for collapse(2) schedule(static)
            for (int i = 0; i < im; ++i) {
                for (int j = 0; j < jm; ++j) {
                    const int jm1 = std::max(j - 1, 0);
                    const int jp1 = std::min(j + 1, jm - 1);
                    for (int k = 0; k < km; ++k) {
                        if (!in_fluid(i, j, k)) continue;
                        const double v_jm1 = in_fluid(i, jm1, k) ? tmp[idx(i,jm1,k)] : tmp[idx(i,j,k)];
                        const double v_jp1 = in_fluid(i, jp1, k) ? tmp[idx(i,jp1,k)] : tmp[idx(i,j,k)];
                        field.x[i][j][k] = tmp[idx(i,j,k)]
                            + coeff * (v_jm1 - 2.0 * tmp[idx(i,j,k)] + v_jp1);
                    }
                }
            }
        }

        // --- along i (vertical, clamped at fluid floor and top) ---
        if (along_i) {
            for (int i = 0; i < im; ++i)
                for (int j = 0; j < jm; ++j)
                    for (int k = 0; k < km; ++k)
                        tmp[idx(i,j,k)] = field.x[i][j][k];

            #pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j < jm; ++j) {
                for (int k = 0; k < km; ++k) {
                    const int i_surf = i_surface
                        ? std::max((*i_surface)[j][k], 0) : 0;
                    for (int i = i_surf; i < im; ++i) {
                        const int im1 = std::max(i - 1, i_surf);
                        const int ip1 = std::min(i + 1, im - 1);
                        field.x[i][j][k] = tmp[idx(i,j,k)]
                            + coeff * (tmp[idx(im1,j,k)]
                                     - 2.0 * tmp[idx(i,j,k)]
                                     + tmp[idx(ip1,j,k)]);
                    }
                }
            }
        }

    } // passes
}


// ============================================================================
// Shapiro (1-2-1) wiggle-damping filter — Array_2D overload
// ============================================================================
void AtomUtils::damp_wiggles(Array_2D& field,
                              bool along_j, bool along_k,
                              double strength,
                              int passes)
{
    const int jm = field.jm;
    const int km = field.km;
    const double coeff = strength * 0.25;

    std::vector<double> tmp(jm * km);

    for (int pass = 0; pass < passes; ++pass) {

        // --- along k (longitude, periodic) ---
        if (along_k) {
            #pragma omp parallel for schedule(static)
            for (int j = 0; j < jm; ++j)
                for (int k = 0; k < km; ++k)
                    tmp[j * km + k] = field.y[j][k];

            #pragma omp parallel for schedule(static)
            for (int j = 0; j < jm; ++j) {
                for (int k = 0; k < km; ++k) {
                    const int km1 = (k - 1 + km) % km;
                    const int kp1 = (k + 1)      % km;
                    field.y[j][k] = tmp[j * km + k]
                        + coeff * (tmp[j * km + km1]
                                 - 2.0 * tmp[j * km + k]
                                 + tmp[j * km + kp1]);
                }
            }
        }

        // --- along j (latitude, clamped at poles) ---
        if (along_j) {
            #pragma omp parallel for schedule(static)
            for (int j = 0; j < jm; ++j)
                for (int k = 0; k < km; ++k)
                    tmp[j * km + k] = field.y[j][k];

            #pragma omp parallel for schedule(static)
            for (int j = 0; j < jm; ++j) {
                const int jm1 = std::max(j - 1, 0);
                const int jp1 = std::min(j + 1, jm - 1);
                for (int k = 0; k < km; ++k) {
                    field.y[j][k] = tmp[j * km + k]
                        + coeff * (tmp[jm1 * km + k]
                                 - 2.0 * tmp[j   * km + k]
                                 + tmp[jp1 * km + k]);
                }
            }
        }

    } // passes
}
