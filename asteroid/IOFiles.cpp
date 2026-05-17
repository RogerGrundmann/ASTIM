#include "cImpactModel.h"

#include <sstream>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;
 
void cImpactModel::ImpactSoundOut(string &bathymetry_name, int n){
    cout << endl << "      ASTIM: ImpactSoundOut" << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    string Name_SoundOut = output_path + "/[" + bathymetry_name + "]_ImpactSound_" + std::to_string(nm) + ".transfer";

    ofstream SoundOut;

    SoundOut.precision(8);
    SoundOut.setf(ios::fixed);

    SoundOut.open(Name_SoundOut);

    if(!SoundOut.is_open()) {
        cerr << "ERROR: could not open ImpactSound file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    cout << "      Transfer file written at time step nm = " << nm << endl;

    // Format each i-slice into its own string in parallel; write the file serially
    // afterwards so the on-disk byte order matches the original ASCII layout.
    std::vector<std::string> chunks(im);

    #pragma omp parallel for schedule(static)
    for(int i = 0; i < im; i++){
        std::ostringstream oss;
        oss.precision(8);
        oss.setf(ios::fixed);
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < km; k++){
                oss << t.x[i][j][k] << " " << r.x[i][j][k] << " " << c.x[i][j][k]
                    << " " << u.x[i][j][k] << " " << v.x[i][j][k] << " " << w.x[i][j][k]
                    << " " << zt.x[i][j][k] << " " << zr.x[i][j][k] << " " << zc.x[i][j][k]
                    << " " << zu.x[i][j][k] << " " << zv.x[i][j][k] << " " << zw.x[i][j][k] << "\n";
            }
        }
        chunks[i] = oss.str();
    }

    for(int i = 0; i < im; i++){
        SoundOut << chunks[i];
    }
    SoundOut.close();

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for ImpactSoundOut\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: ImpactSoundOut ended" << endl;
    return;
}
/*
*
*/
void cImpactModel::ImpactSoundIn(string &bathymetry_name, int n){
    cout << endl << "      ASTIM: ImpactSoundIn" << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    string Name_SoundIn = output_path + "/[" + bathymetry_name + "]_ImpactSound_" + std::to_string(n) + ".transfer";

    ifstream SoundIn;

    SoundIn.precision(8);
    SoundIn.setf(ios::fixed);

    SoundIn.open(Name_SoundIn);

    if(!SoundIn.is_open()) {
        cerr << "ERROR: could not open ImpactSound file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    cout << "      Transfer file read at time step nm = " << nm << endl;

    // Slurp the file into per-line strings serially, then parse in parallel.
    // One line per (i,j,k) cell, in (i, j, k) row-major order.
    std::vector<std::string> lines;
    lines.reserve((size_t)im * jm * km);
    {
        std::string line;
        while(std::getline(SoundIn, line)){
            if(!line.empty()) lines.push_back(std::move(line));
        }
    }
    SoundIn.close();

    if((long long)lines.size() < (long long)im * jm * km){
        cerr << "ERROR: ImpactSound transfer file truncated: have "
             << lines.size() << " lines, expected " << (long long)im*jm*km << "\n";
        abort();
    }

    #pragma omp parallel for schedule(static)
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            for(int k = 0; k < km; k++){
                const size_t idx = (size_t)i*jm*km + (size_t)j*km + k;
                std::istringstream iss(lines[idx]);
                iss >> t.x[i][j][k] >> r.x[i][j][k] >> c.x[i][j][k]
                    >> u.x[i][j][k] >> v.x[i][j][k] >> w.x[i][j][k]
                    >> zt.x[i][j][k] >> zr.x[i][j][k] >> zc.x[i][j][k]
                    >> zu.x[i][j][k] >> zv.x[i][j][k] >> zw.x[i][j][k];
            }
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for ImpactSoundIn\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: ImpactSoundIn ended" << endl;
    return;
}
/*
*
*/
/*
*
*/
void cImpactModel::writeData(std::string &bathymetry_name, string& filepath, int n){
    cout << endl << "      ASTIM: writeData" << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    int i_radial = 1;
    paraview_vtk_radial(bathymetry_name, i_radial, n);

    int j_longal = 70;
    paraview_vtk_longal(bathymetry_name, j_longal, n);

    int k_zonal = 277;
    paraview_vtk_zonal(bathymetry_name, k_zonal, n);

    if((paraview_panorama_flag)&&(panorama == panorama_max)){
        paraview_vts_panorama(bathymetry_name, n);
        panorama = 0;
    }

    // Save the transfer file at the run's terminal absolute step (nm_last + nm),
    // so the next run can resume by setting nm_last to that value.
    if(n == nm_last + nm)    ImpactSoundOut(bathymetry_name, n);

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for writeData\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: writeData ended" << endl;
}

