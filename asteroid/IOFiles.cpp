#include "cImpactModel.h"

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

// ----------------------------------------------------------------------------
// Restart (transfer) files
//
// Two formats, selected by the transfer_binary config flag:
//   .bin       binary, bit-exact, ~257 MB   (transfer_binary = true, default)
//   .transfer  ASCII, 8 fixed decimals, ~364 MB (legacy format)
//
// Binary is what you want for restarting at higher iteration counts: the state
// round-trips exactly (the ASCII format writes 8 FIXED decimals, so anything
// below 1e-8 is flushed to zero on every save), it is smaller and much faster,
// and the header carries the absolute step and the model clock so a resumed run
// continues with the right time rather than restarting it at 0.
//
// Both formats are tagged with the ABSOLUTE step number, so successive runs
// leave a chain of restart points instead of overwriting one another.
// ----------------------------------------------------------------------------

namespace {
    const char   ASTIM_BIN_MAGIC[8] = {'A','S','T','I','M','B','I','N'};
    const int32_t ASTIM_BIN_VERSION = 1;
    const int32_t ASTIM_BIN_PROGNOSTIC = 12;   // t r c u v w + their z* shadows
    const int32_t ASTIM_BIN_EXACT      = 30;   // ... plus the 18 RK coefficient arrays

    string transfer_path(const string &output_path, const string &bathymetry_name,
                         int n, bool binary){
        return output_path + "/[" + bathymetry_name + "]_ImpactSound_"
             + std::to_string(n) + (binary ? ".bin" : ".transfer");
    }
}

// The 12 prognostic fields carried across a restart, in file order.
std::vector<Array*> cImpactModel::transfer_fields(){
    return { &t, &r, &c, &u, &v, &w, &zt, &zr, &zc, &zu, &zv, &zw };
}

// The RK coefficient/forcing arrays. SolutionProcedureImp::run() evaluates
// RK_RHS between substages only, so its FIRST substage consumes the K_*/K_d*/f_*
// left behind by the previous time step — they are carry-over state, not scratch.
// A restart that does not reproduce them starts its first step from zeroed
// coefficients and immediately leaves the trajectory of the uninterrupted run.
std::vector<Array*> cImpactModel::rk_state_fields(){
    return { &K_t, &K_r, &K_c, &K_u, &K_v, &K_w,
             &K_dt, &K_dr, &K_dc, &K_du, &K_dv, &K_dw,
             &ft, &fr, &fc, &fu, &fv, &fw };
}

void cImpactModel::ImpactSoundOutBinary(const string &path, int n){
    FILE *f = fopen(path.c_str(), "wb");
    if(!f){
        cerr << "ERROR: could not open ImpactSound binary file " << path
             << " " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    const int32_t dims[4] = { im, jm, km, n };
    // The clock is dt-uniform, so the elapsed time after n completed steps is
    // exactly n*dt. Deriving it rather than storing the live `time` keeps the
    // header independent of where in the loop the save happens (`time` is
    // advanced at the very end of an iteration, after the checkpoint).
    const double  meta[3] = { (double)n * dt, L_atm, a_0 };
    const int32_t n_fields = transfer_exact ? ASTIM_BIN_EXACT : ASTIM_BIN_PROGNOSTIC;

    bool ok = fwrite(ASTIM_BIN_MAGIC, 1, sizeof(ASTIM_BIN_MAGIC), f) == sizeof(ASTIM_BIN_MAGIC)
           && fwrite(&ASTIM_BIN_VERSION, sizeof(int32_t), 1, f) == 1
           && fwrite(dims, sizeof(int32_t), 4, f) == 4
           && fwrite(meta, sizeof(double), 3, f) == 3
           && fwrite(&n_fields, sizeof(int32_t), 1, f) == 1;

    // Field-major; each (i,j) row of km doubles is contiguous in the Array.
    std::vector<Array*> fields = transfer_fields();
    if(transfer_exact){
        std::vector<Array*> rk = rk_state_fields();
        fields.insert(fields.end(), rk.begin(), rk.end());
    }
    for(size_t fi = 0; ok && fi < fields.size(); fi++){
        Array *a = fields[fi];
        for(int i = 0; ok && i < im; i++){
            for(int j = 0; j < jm; j++){
                if(fwrite(a->x[i][j], sizeof(double), km, f) != (size_t)km){ ok = false; break; }
            }
        }
    }

    if(!ok || fclose(f) != 0){
        cerr << "ERROR: short write on ImpactSound binary file " << path
             << " (disk full?) " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }
}

void cImpactModel::ImpactSoundInBinary(const string &path){
    FILE *f = fopen(path.c_str(), "rb");
    if(!f){
        cerr << "ERROR: could not open ImpactSound binary file " << path
             << " " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    char    magic[8];
    int32_t version = 0, dims[4] = {0,0,0,0}, n_fields = 0;
    double  meta[3] = {0.0, 0.0, 0.0};

    bool ok = fread(magic, 1, sizeof(magic), f) == sizeof(magic)
           && fread(&version, sizeof(int32_t), 1, f) == 1
           && fread(dims, sizeof(int32_t), 4, f) == 4
           && fread(meta, sizeof(double), 3, f) == 3
           && fread(&n_fields, sizeof(int32_t), 1, f) == 1;

    if(!ok || memcmp(magic, ASTIM_BIN_MAGIC, sizeof(magic)) != 0){
        cerr << "ERROR: " << path << " is not an ASTIM binary restart file\n";
        abort();
    }
    if(version != ASTIM_BIN_VERSION
       || (n_fields != ASTIM_BIN_PROGNOSTIC && n_fields != ASTIM_BIN_EXACT)){
        cerr << "ERROR: " << path << " has restart format version " << version
             << " with " << n_fields << " fields, this build expects version "
             << ASTIM_BIN_VERSION << " with " << ASTIM_BIN_PROGNOSTIC
             << " or " << ASTIM_BIN_EXACT << "\n";
        abort();
    }
    if(dims[0] != im || dims[1] != jm || dims[2] != km){
        cerr << "ERROR: " << path << " was written on a " << dims[0] << "x"
             << dims[1] << "x" << dims[2] << " grid, this build is "
             << im << "x" << jm << "x" << km << "\n";
        abort();
    }

    std::vector<Array*> fields = transfer_fields();
    if(n_fields == ASTIM_BIN_EXACT){
        std::vector<Array*> rk = rk_state_fields();
        fields.insert(fields.end(), rk.begin(), rk.end());
    } else {
        cout << "      NOTE: " << path << " carries the prognostic fields only;"
             << " the first step after this restart starts from zeroed RK"
             << " coefficients, so the run will not track an uninterrupted one."
             << endl;
    }
    for(size_t fi = 0; ok && fi < fields.size(); fi++){
        Array *a = fields[fi];
        for(int i = 0; ok && i < im; i++){
            for(int j = 0; j < jm; j++){
                if(fread(a->x[i][j], sizeof(double), km, f) != (size_t)km){ ok = false; break; }
            }
        }
    }
    fclose(f);

    if(!ok){
        cerr << "ERROR: ImpactSound binary restart file truncated: " << path << "\n";
        abort();
    }

    // The saved model clock is authoritative — it keeps time_step/space_step
    // continuous across the restart.
    time = meta[0];
    cout << "      restart state read from " << path << " (absolute step "
         << dims[3] << ", time " << time << ")" << endl;
}

void cImpactModel::ImpactSoundOut(string &bathymetry_name, int n){
    cout << endl << "      ASTIM: ImpactSoundOut" << endl;

    auto begin = std::chrono::high_resolution_clock::now();

    // Tagged with the ABSOLUTE step n (not nm, the per-run step budget), so a
    // chain of resumed runs writes 200, 400, 600 ... instead of overwriting the
    // same file every time.
    string Name_SoundOut = transfer_path(output_path, bathymetry_name, n, transfer_binary);

    if(transfer_binary){
        cout << "      Transfer file written at absolute time step n = " << n << endl;
        ImpactSoundOutBinary(Name_SoundOut, n);

        auto end = std::chrono::high_resolution_clock::now();
        auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
        printf(" time measured: %.3f seconds for ImpactSoundOut\n", elapsed.count() * 1e-9);

        cout << "      ASTIM: ImpactSoundOut ended" << endl;
        return;
    }

    ofstream SoundOut;

    SoundOut.precision(8);
    SoundOut.setf(ios::fixed);

    SoundOut.open(Name_SoundOut);

    if(!SoundOut.is_open()) {
        cerr << "ERROR: could not open ImpactSound file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    cout << "      Transfer file written at absolute time step n = " << n << endl;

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

    // Prefer the binary restart file; fall back to the legacy ASCII one so
    // existing .transfer files stay usable after switching transfer_binary on.
    const string bin_path   = transfer_path(output_path, bathymetry_name, n, true);
    const string ascii_path = transfer_path(output_path, bathymetry_name, n, false);

    {
        FILE *probe = fopen(bin_path.c_str(), "rb");
        if(probe){
            fclose(probe);
            ImpactSoundInBinary(bin_path);

            auto end = std::chrono::high_resolution_clock::now();
            auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
            printf(" time measured: %.3f seconds for ImpactSoundIn\n", elapsed.count() * 1e-9);

            cout << "      ASTIM: ImpactSoundIn ended" << endl;
            return;
        }
    }

    ifstream SoundIn;

    SoundIn.precision(8);
    SoundIn.setf(ios::fixed);

    SoundIn.open(ascii_path);

    if(!SoundIn.is_open()) {
        cerr << "ERROR: could not open ImpactSound file, tried\n        " << bin_path
             << "\n        " << ascii_path << "\n"
             << "        " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }

    cout << "      Transfer file read at absolute time step n = " << n << endl;

    // The ASCII format carries no model clock; the step is dt-uniform, so the
    // elapsed time at the restart point is exactly n * dt.
    time = (double)n * dt;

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

    // Refresh the reported background (u_atm/v_atm/w_atm) as the live zonal mean
    // of the evolving total field before the writers consume it, so u_pert is the
    // impact departure from a background that responds to the impact.
    updateBackgroundCirculation();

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
    // so the next run can resume by setting nm_last to that value. Intermediate
    // checkpoints are written from the time loop instead of here, so that they
    // keep their own cadence rather than being tied to the ParaView interval.
    if(n == nm_last + nm)    ImpactSoundOut(bathymetry_name, n);

    auto end = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" time measured: %.3f seconds for writeData\n", elapsed.count() * 1e-9);

    cout << "      ASTIM: writeData ended" << endl;
}

