/*
 * Atmosphere General Circulation Modell (AGCM) applied to laminar flow
 * Program for the computation of geo-atmospherical circulating flows in a spherical shell
 * Finite difference scheme for the solution of the 3D Navier-Stokes equations
 * with 2 additional transport equations to describe the water vapour and co2 dust
 * 4. order Runge-Kutta scheme to solve 2. order differential equations
 * 
 * class to write sequel, transfer and paraview files
*/
#include "cImpactModel.h"

#include <algorithm>
#include <cmath>

using namespace std;

namespace ParaViewImpact{
    // Mean earth radius in m, used only to work out the physical aspect ratio
    // of the vertical section plots (metres per index in each direction).
    const double R_earth = 6371000.0;

    // Each dump_* helper writes (a * multiplier + shift) so callers can do an
    // affine conversion (e.g. K→°C) without a second pass over the field.
    void dump_array(const string &name, Array &a, double multiplier, ofstream &f, double shift = 0.0){
        f <<  "    <DataArray type=\"Float32\" Name=\"" << name << "\" format=\"ascii\">\n";
        for(int k = 0; k < a.km; k++){
            for(int j = 0; j < a.jm; j++){
                for(int i = 0; i < a.im; i++){
                    f << (a.x[i][j][k] * multiplier + shift) << endl;
                }
                f << "\n";
            }
            f << "\n";
        }
        f << "\n";
        f << "    </DataArray>\n";
    }

    // Like dump_array but writes the departure (a - b) * multiplier, for the
    // impact response u_pert = u - u_atm etc. on the full panorama grid.
    void dump_array_diff(const string &name, Array &a, Array &b, double multiplier, ofstream &f){
        f <<  "    <DataArray type=\"Float32\" Name=\"" << name << "\" format=\"ascii\">\n";
        for(int k = 0; k < a.km; k++){
            for(int j = 0; j < a.jm; j++){
                for(int i = 0; i < a.im; i++){
                    f << ((a.x[i][j][k] - b.x[i][j][k]) * multiplier) << endl;
                }
                f << "\n";
            }
            f << "\n";
        }
        f << "\n";
        f << "    </DataArray>\n";
    }

    void dump_radial(const string &desc, Array &a, double multiplier, int i, ofstream &f, double shift = 0.0){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int j = 0; j < a.jm; j++){
            for(int k = 0; k < a.km; k++){
                f << (a.x[i][j][k] * multiplier + shift) << endl;
            }
        }
    }

    void dump_radial_2d(const string &desc, Array_2D &a, double multiplier, ofstream &f, double shift = 0.0){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int j = 0; j < a.jm; j++){
            for(int k = 0; k < a.km; k++){
                f << (a.y[j][k] * multiplier + shift) << endl;
            }
        }
    }

    void dump_zonal(const string &desc, Array &a, double multiplier, int k, ofstream &f, double shift = 0.0){
        f <<  "SCALARS " << desc << " float " << 1 << endl;
        f <<  "LOOKUP_TABLE default" << endl;
        for(int i = 0; i < a.im; i++){
            for(int j = 0; j < a.jm; j++){
                f << (a.x[i][j][k] * multiplier + shift) << endl;
            }
        }
    }

    // Perturbation helpers: write (a - b) * multiplier. The prognostic u/v/w
    // carry the basic circulation and the impact response summed together, so
    // the impact's effect on the global flow is invisible in the total whenever
    // one of the two dominates. Subtracting the steady u_atm/v_atm/w_atm makes
    // it a field in its own right.
    void dump_radial_diff(const string &desc, Array &a, Array &b, double multiplier, int i, ofstream &f){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int j = 0; j < a.jm; j++){
            for(int k = 0; k < a.km; k++){
                f << ((a.x[i][j][k] - b.x[i][j][k]) * multiplier) << endl;
            }
        }
    }

    void dump_zonal_diff(const string &desc, Array &a, Array &b, double multiplier, int k, ofstream &f){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int i = 0; i < a.im; i++){
            for(int j = 0; j < a.jm; j++){
                f << ((a.x[i][j][k] - b.x[i][j][k]) * multiplier) << endl;
            }
        }
    }

    void dump_longal_diff(const string &desc, Array &a, Array &b, double multiplier, int j, ofstream &f){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int i = 0; i < a.im; i++){
            for(int k = 0; k < a.km; k++){
                f << ((a.x[i][j][k] - b.x[i][j][k]) * multiplier) << endl;
            }
        }
    }

    void dump_longal(const string &desc, Array &a, double multiplier, int j, ofstream &f, double shift = 0.0){
        f << "SCALARS " << desc << " float " << 1 << endl;
        f << "LOOKUP_TABLE default" << endl;
        for(int i = 0; i < a.im; i++){
            for(int k = 0; k < a.km; k++){
                f << (a.x[i][j][k] * multiplier + shift) << endl;
            }
        }
    }
}
/*
*
*/
void cImpactModel::paraview_vts_panorama(string &bathymetry_name, int n){
    using namespace ParaViewImpact;
    double x, y, z, dx, dy, dz;
    stringstream Impact_panorama_vts_File_Name;
    Impact_panorama_vts_File_Name << output_path + "/[" << bathymetry_name << "]_Yuc_panorama_" << n << ".vts";
    ofstream Impact_panorama_vts_File;
    Impact_panorama_vts_File.precision(4);
    Impact_panorama_vts_File.setf(ios::fixed);
    Impact_panorama_vts_File.open(Impact_panorama_vts_File_Name.str().c_str(), ios_base::out);
    if(!Impact_panorama_vts_File.is_open()){
        cerr << "ERROR: could not open paraview_vts_panorama file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }
    Impact_panorama_vts_File <<  "<?xml version=\"1.0\"?>\n"  << endl;
    Impact_panorama_vts_File <<  "<VTKFile type=\"StructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"  << endl;
    Impact_panorama_vts_File <<  " <StructuredGrid WholeExtent=\"" << 1 << " "<< im << " "<< 1 << " " << jm << " "<< 1 << " " << km << "\">\n"  << endl;
    Impact_panorama_vts_File <<  "  <Piece Extent=\"" << 1 << " "<< im << " "<< 1 << " " << jm << " "<< 1 << " " << km << "\">\n"  << endl;
    Impact_panorama_vts_File <<  "   <PointData Vectors=\"Velocity\" Scalars=\"topography temperature p_imp r_imp dust u v w u_pert v_pert w_pert velocity Mach_number\">\n"  << endl;

    // Wind vector (up, south, east) as written to the file. With
    // panorama_real_coordinates it is turned into the axes of the sphere:
    // x to 0 deg longitude, y to 90 deg east, z to the north pole.
    auto vec = [&](int j, int k, double up, double south, double east){
        if(panorama_real_coordinates){
            const double st = sin(the.z[j]), ct = cos(the.z[j]);
            const double sp = sin(phi.z[k]), cp = cos(phi.z[k]);
            Impact_panorama_vts_File << (up*st + south*ct)*cp - east*sp << " "
                << (up*st + south*ct)*sp + east*cp << " " << up*ct - south*st << endl;
        }
        else Impact_panorama_vts_File << up << " " << south << " " << east << endl;
    };

    Impact_panorama_vts_File <<  "    <DataArray type=\"Float32\" NumberOfComponents=\"3\" Name=\"Velocity\" format=\"ascii\">\n"  << endl;
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                vec(j, k, u.x[i][j][k] * a_0, v.x[i][j][k] * a_0, w.x[i][j][k] * a_0);
            }
            Impact_panorama_vts_File <<  "\n"  << endl;
        }
        Impact_panorama_vts_File <<  "\n"  << endl;
    }
    Impact_panorama_vts_File <<  "    </DataArray>\n" << endl;

    Impact_panorama_vts_File <<  "    <DataArray type=\"Float32\" NumberOfComponents=\"3\" Name=\"Velocity_Atm\" format=\"ascii\">\n"  << endl;
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                vec(j, k, u_atm.x[i][j][k] * a_0, v_atm.x[i][j][k] * a_0, w_atm.x[i][j][k] * a_0);
            }
            Impact_panorama_vts_File <<  "\n"  << endl;
        }
        Impact_panorama_vts_File <<  "\n"  << endl;
    }
    Impact_panorama_vts_File <<  "    </DataArray>\n" << endl;

    // Impact response = total minus background (u_atm is the live zonal mean, so
    // this isolates the plume from the circulation). Vector for glyphs/streamlines
    // plus the components as scalars for colouring.
    Impact_panorama_vts_File <<  "    <DataArray type=\"Float32\" NumberOfComponents=\"3\" Name=\"Velocity_Pert\" format=\"ascii\">\n"  << endl;
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                vec(j, k, (u.x[i][j][k] - u_atm.x[i][j][k]) * a_0,
                    (v.x[i][j][k] - v_atm.x[i][j][k]) * a_0,
                    (w.x[i][j][k] - w_atm.x[i][j][k]) * a_0);
            }
            Impact_panorama_vts_File <<  "\n"  << endl;
        }
        Impact_panorama_vts_File <<  "\n"  << endl;
    }
    Impact_panorama_vts_File <<  "    </DataArray>\n" << endl;

    dump_array("topography", h, 1.0, Impact_panorama_vts_File);
    dump_array("temperature", t, t_0, Impact_panorama_vts_File, -273.15);  // °C
    dump_array("p_imp", p, 1.0, Impact_panorama_vts_File);
    dump_array("r_imp", r, r_0, Impact_panorama_vts_File);
    dump_array("dust", c, c_0_land, Impact_panorama_vts_File);
    dump_array("u", u, a_0, Impact_panorama_vts_File);
    dump_array("v", v, a_0, Impact_panorama_vts_File);
    dump_array("w", w, a_0, Impact_panorama_vts_File);
//    dump_array("u_atm", u_atm, a_0, Impact_panorama_vts_File);
//    dump_array("v_atm", v_atm, a_0, Impact_panorama_vts_File);
//    dump_array("w_atm", w_atm, a_0, Impact_panorama_vts_File);
    dump_array_diff("u_pert", u, u_atm, a_0, Impact_panorama_vts_File);
    dump_array_diff("v_pert", v, v_atm, a_0, Impact_panorama_vts_File);
    dump_array_diff("w_pert", w, w_atm, a_0, Impact_panorama_vts_File);
    dump_array("velocity", velocity, 1.0, Impact_panorama_vts_File);   // already m/s from MachNumber
//    dump_array("speed_sound", speed_sound, 1.0, Impact_panorama_vts_File);
    dump_array("Mach_number", Mach, 1.0, Impact_panorama_vts_File);
//    dump_array("residuum", residuum, 1.0, Impact_panorama_vts_File);

    Impact_panorama_vts_File <<  "   </PointData>\n" << endl;
    Impact_panorama_vts_File <<  "   <Points>\n"  << endl;
    Impact_panorama_vts_File <<  "    <DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n"  << endl;
    // A regular (im x jm x km) index-space lattice: point (i,j,k) sits at
    // (i*dx, j*dy, k*dz). Written i-fastest, then j, then k, to match the
    // PointData arrays above and the WholeExtent "1 im 1 jm 1 km". The previous
    // logic forced x = 0 on the whole k==0 plane and j==0 row and otherwise
    // accumulated x incorrectly, which collapsed points onto each other and gave
    // zero-volume cells — ParaView then failed to invert their Jacobian
    // ("Unable to factor linear system" / "Cannot compute gradient of grid").
    dx = 0.1;
    dy = 0.1;
    dz = 0.1;
    for(int k = 0; k < km; k++){
        for(int j = 0; j < jm; j++){
            for(int i = 0; i < im; i++){
                x = i * dx;
                y = j * dy;
                z = k * dz;
                if(panorama_real_coordinates){                          // km
                    // Pole points 0.25 deg off the axis: on it all longitudes meet, the cells
                    // have no volume and ParaView cannot compute gradients there.
                    const double tp = std::min(std::max(the.z[j], 0.25*M_PI/180.0), 179.75*M_PI/180.0);
                    const double R = rad.z[i] * L_atm / 1000.0;
                    x = R * sin(tp) * cos(phi.z[k]);
                    y = R * sin(tp) * sin(phi.z[k]);
                    z = R * cos(tp);
                }
                Impact_panorama_vts_File << x << " " << y << " " << z  << endl;
            }
            Impact_panorama_vts_File <<  "\n"  << endl;
        }
        Impact_panorama_vts_File <<  "\n"  << endl;
    }
    Impact_panorama_vts_File <<  "    </DataArray>\n"  << endl;
    Impact_panorama_vts_File <<  "   </Points>\n"  << endl;
    Impact_panorama_vts_File <<  "  </Piece>\n"  << endl;
    Impact_panorama_vts_File <<  " </StructuredGrid>\n"  << endl;
    Impact_panorama_vts_File <<  "</VTKFile>\n"  << endl;
    Impact_panorama_vts_File.close();

    cout << "   File:  " << "[" << bathymetry_name << "]_Yuc_panorama_" 
        << n << ".vts" 
        << "  has been written to Directory:  " << output_path << endl;
    return;
}
/*
*
*/
void cImpactModel::paraview_vtk_radial(string &bathymetry_name, 
    int i_radial, int n){
    using namespace ParaViewImpact;
    double x, y, z, dx, dy;
    int j_max = jm;
    int k_max = km;
    stringstream Impact_radial_File_Name;
    Impact_radial_File_Name << output_path + "/[" <<  bathymetry_name << "]_Yuc_radial_" << i_radial << "_" << n << ".vtk";
    ofstream Impact_vtk_radial_File;
    Impact_vtk_radial_File.precision(4);
    Impact_vtk_radial_File.setf(ios::fixed);
    Impact_vtk_radial_File.open(Impact_radial_File_Name.str().c_str(), ios_base::out);
    if(!Impact_vtk_radial_File.is_open()){
        cerr << "ERROR: could not open paraview_vtk_radial file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }
    Impact_vtk_radial_File <<  "# vtk DataFile Version 3.0" << endl;
    Impact_vtk_radial_File <<  "Radial_Data_Impact_Circulation\n";
    Impact_vtk_radial_File <<  "ASCII" << endl;
    Impact_vtk_radial_File <<  "DATASET STRUCTURED_GRID" << endl;
    Impact_vtk_radial_File <<  "DIMENSIONS " << k_max << " "<< j_max << " " << 1 << endl;
    Impact_vtk_radial_File <<  "POINTS " << j_max * k_max << " float" << endl;
    x = 0.0;
    y = 0.0;
    z = 0.0;
    dx = 0.1;
    dy = 0.1;

    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            if(k == 0) y = 0.0;
            else y = y + dy;

            Impact_vtk_radial_File << x << " " << y << " "<< z << endl;
        }
        y = 0.0;
        x = x + dx;
    }
    Impact_vtk_radial_File <<  "POINT_DATA " << j_max * k_max << endl;
    if(i_radial != 0){
    dump_radial("topography", h, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("temperature", t, t_0, i_radial, Impact_vtk_radial_File, -273.15);  // °C
    dump_radial("p_stat", p_stat, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("rho", rho, use_true_density ? 1.0 : r_0, i_radial, Impact_vtk_radial_File);
    dump_radial("p_imp", p, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("r_imp", r, r_0, i_radial, Impact_vtk_radial_File);
    dump_radial("dust", c, c_0_land, i_radial, Impact_vtk_radial_File);
    dump_radial("u", u, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("v", v, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("w", w, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("u_atm", u_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("v_atm", v_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("w_atm", w_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial_diff("u_pert", u, u_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial_diff("v_pert", v, v_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial_diff("w_pert", w, w_atm, a_0, i_radial, Impact_vtk_radial_File);
    dump_radial("velocity", velocity, 1.0, i_radial, Impact_vtk_radial_File);   // already m/s from MachNumber
    dump_radial("speed_sound", speed_sound, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("Mach_number", Mach, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zt", zt, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zr", zr, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zc", zc, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zu", zu, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zv", zv, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("zw", zw, 1.0, i_radial, Impact_vtk_radial_File);
    dump_radial("residuum", residuum, 1.0, i_radial, Impact_vtk_radial_File);
    }

    // Components in m/s, matching the scalar blocks above. Both components lie
    // in the horizontal plane here, so no aspect correction is needed.
    Impact_vtk_radial_File <<  "VECTORS v-w-Cell float " << endl;
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            Impact_vtk_radial_File << v.x[i_radial][j][k] * a_0
                << " " << w.x[i_radial][j][k] * a_0 << " " << z << endl;
        }
    }

    Impact_vtk_radial_File <<  "VECTORS v-w-Atm float " << endl;
    for(int j = 0; j < jm; j++){
        for(int k = 0; k < km; k++){
            Impact_vtk_radial_File << v_atm.x[i_radial][j][k] * a_0
                << " " << w_atm.x[i_radial][j][k] * a_0 << " " << z << endl;
        }
    }

    Impact_vtk_radial_File.close();
    cout << "   File:  " << "[" <<  bathymetry_name << "]_Yuc_radial_" 
        << i_radial << "_" << n << ".vtk" 
        << "  has been written to Directory:  " << output_path << endl;
    return;
}
/*
*
*/
void cImpactModel::paraview_vtk_zonal(string &bathymetry_name, 
    int k_zonal, int n){
    using namespace ParaViewImpact;
    double x, y, z, dx, dy;
    int i_max = im;
    int j_max = jm;
    stringstream Impact_zonal_File_Name;
    Impact_zonal_File_Name << output_path + "/[" << bathymetry_name << "]_Yuc_zonal_" << k_zonal << "_" << n << ".vtk";
    ofstream Impact_vtk_zonal_File;
    Impact_vtk_zonal_File.precision(4);
    Impact_vtk_zonal_File.setf(ios::fixed);
    Impact_vtk_zonal_File.open(Impact_zonal_File_Name.str().c_str(), ios_base::out);
    if(!Impact_vtk_zonal_File.is_open()){
        cerr << "ERROR: could not open paraview_vtk_zonal file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }
    Impact_vtk_zonal_File <<  "# vtk DataFile Version 3.0" << endl;
    Impact_vtk_zonal_File <<  "Zonal_Data_Impact_Circulation\n";
    Impact_vtk_zonal_File <<  "ASCII" << endl;
    Impact_vtk_zonal_File <<  "DATASET STRUCTURED_GRID" << endl;
    Impact_vtk_zonal_File <<  "DIMENSIONS " << j_max << " "<< i_max << " " << 1 << endl;
    Impact_vtk_zonal_File <<  "POINTS " << i_max * j_max << " float" << endl;
    x = 0.0;
    y = 0.0;
    z = 0.0;
    dx = 0.1;
//    dy = 0.05;
    dy = 0.1;
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            if(j == 0) y = 0.0;
            else y = y + dy;
            Impact_vtk_zonal_File << x << " " << y << " "<< z << endl;
        }
        y = 0.0;
        x = x + dx;
    }
    Impact_vtk_zonal_File <<  "POINT_DATA " << i_max * j_max << endl;
    dump_zonal("topography", h, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("temperature", t, t_0, k_zonal, Impact_vtk_zonal_File, -273.15);  // °C
    dump_zonal("p_stat", p_stat, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("rho", rho, use_true_density ? 1.0 : r_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("p_imp", p, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("r_imp", r, r_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("dust", c, c_0_land, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("u", u, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("v", v, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("w", w, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("u_atm", u_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("v_atm", v_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("w_atm", w_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal_diff("u_pert", u, u_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal_diff("v_pert", v, v_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal_diff("w_pert", w, w_atm, a_0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("velocity", velocity, 1.0, k_zonal, Impact_vtk_zonal_File);   // already m/s from MachNumber
    dump_zonal("speed_sound", speed_sound, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("Mach_number", Mach, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zt", zt, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zr", zr, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zc", zc, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zu", zu, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zv", zv, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("zw", zw, 1.0, k_zonal, Impact_vtk_zonal_File);
    dump_zonal("residuum", residuum, 1.0, k_zonal, Impact_vtk_zonal_File);

    // In-plane vectors, m/s (a_0 scaling). Both components are true velocity, so
    // these show the actual meridional flow for glyphs and streamlines. (The
    // aspect-exaggerated *-plot variants were dropped: they multiply the vertical
    // component by ~222 to correct the squashed index-space plot, which only
    // helps when the vertical velocity is tiny; here the plume — and its leakage
    // into the zonal-mean vertical — makes u dominate and the glyphs go vertical.)
    Impact_vtk_zonal_File <<  "VECTORS u-v-Cell float" << endl;
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            Impact_vtk_zonal_File << u.x[i][j][k_zonal] * a_0 << " "
                << v.x[i][j][k_zonal] * a_0 << " " << z << endl;
        }
    }

    Impact_vtk_zonal_File <<  "VECTORS u-v-Atm float" << endl;
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            Impact_vtk_zonal_File << u_atm.x[i][j][k_zonal] * a_0 << " "
                << v_atm.x[i][j][k_zonal] * a_0 << " " << z << endl;
        }
    }

    Impact_vtk_zonal_File <<  "VECTORS u-v-Pert float" << endl;
    for(int i = 0; i < im; i++){
        for(int j = 0; j < jm; j++){
            Impact_vtk_zonal_File << (u.x[i][j][k_zonal] - u_atm.x[i][j][k_zonal]) * a_0 << " "
                << (v.x[i][j][k_zonal] - v_atm.x[i][j][k_zonal]) * a_0 << " " << z << endl;
        }
    }

    Impact_vtk_zonal_File.close();
    cout << "   File:  " << "[" << bathymetry_name << "]_Yuc_zonal_" 
        << k_zonal << "_" << n << ".vtk" 
        << "  has been written to Directory:  " << output_path << endl;
    return;
}
/*
*
*/
void cImpactModel::paraview_vtk_longal(string &bathymetry_name, 
    int j_longal, int n){
    using namespace ParaViewImpact;
    double x, y, z, dx, dz;
    int i_max = im;
    int k_max = km;
    stringstream Impact_longal_File_Name;
    Impact_longal_File_Name <<  output_path + "/[" << bathymetry_name << "]_Yuc_longal_" << j_longal << "_" << n << ".vtk";
    ofstream Impact_vtk_longal_File;
    Impact_vtk_longal_File.precision(4);
    Impact_vtk_longal_File.setf(ios::fixed);
    Impact_vtk_longal_File.open(Impact_longal_File_Name.str().c_str(), ios_base::out);
    if(!Impact_vtk_longal_File.is_open()){
        cerr << "ERROR: could not open paraview_vtk_longal file " << __FILE__ << " at line " << __LINE__ << "\n";
        abort();
    }
    Impact_vtk_longal_File <<  "# vtk DataFile Version 3.0" << endl;
    Impact_vtk_longal_File <<  "Longitudinal_Data_Impact_Circulation\n";
    Impact_vtk_longal_File <<  "ASCII" << endl;
    Impact_vtk_longal_File <<  "DATASET STRUCTURED_GRID" << endl;
    Impact_vtk_longal_File <<  "DIMENSIONS " << k_max << " "<< i_max << " " << 1 << endl;
    Impact_vtk_longal_File <<  "POINTS " << i_max * k_max << " float" << endl;
    x = 0.0;
    y = 0.0;
    z = 0.0;
    dx = 0.1;
//    dz = 0.025;
    dz = 0.1;
    for(int i = 0; i < im; i++){
        for(int k = 0; k < km; k++){
            if(k == 0) z = 0.0;
            else z = z + dz;
            Impact_vtk_longal_File << x << " " << y << " "<< z << endl;
        }
        z = 0.0;
        x = x + dx;
    }
    Impact_vtk_longal_File <<  "POINT_DATA " << i_max * k_max << endl;
    dump_longal("topography", h, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("temperature", t, t_0, j_longal, Impact_vtk_longal_File, -273.15);  // °C
    dump_longal("p_stat", p_stat, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("rho", rho, use_true_density ? 1.0 : r_0, j_longal, Impact_vtk_longal_File);
    dump_longal("p_imp", p, 1.0, j_longal, Impact_vtk_longal_File);   // MPa, as in the other writers
    dump_longal("r_imp", r, r_0, j_longal, Impact_vtk_longal_File);
    dump_longal("dust", c, c_0_land, j_longal, Impact_vtk_longal_File);
    dump_longal("u", u, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("v", v, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("w", w, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("u_atm", u_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("v_atm", v_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("w_atm", w_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal_diff("u_pert", u, u_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal_diff("v_pert", v, v_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal_diff("w_pert", w, w_atm, a_0, j_longal, Impact_vtk_longal_File);
    dump_longal("velocity", velocity, 1.0, j_longal, Impact_vtk_longal_File);   // already m/s from MachNumber
    dump_longal("speed_sound", speed_sound, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("Mach_number", Mach, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zt", zt, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zr", zr, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zc", zc, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zu", zu, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zv", zv, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("zw", zw, 1.0, j_longal, Impact_vtk_longal_File);
    dump_longal("residuum", residuum, 1.0, j_longal, Impact_vtk_longal_File);

    // In-plane vectors, m/s (a_0 scaling): true (u, w) velocity, for glyphs and
    // for streamlines where the vertical branch is comparable to the zonal wind.
    Impact_vtk_longal_File <<  "VECTORS u-w-Cell float" << endl;
    for(int i = 0; i < im; i++){
        for(int k = 0; k < km; k++){
            Impact_vtk_longal_File << u.x[i][j_longal][k] * a_0
                << " " << y << " " << w.x[i][j_longal][k] * a_0 << endl;
        }
    }

    Impact_vtk_longal_File <<  "VECTORS u-w-Atm float" << endl;
    for(int i = 0; i < im; i++){
        for(int k = 0; k < km; k++){
            Impact_vtk_longal_File << u_atm.x[i][j_longal][k] * a_0
                << " " << y << " " << w_atm.x[i][j_longal][k] * a_0 << endl;
        }
    }

    Impact_vtk_longal_File <<  "VECTORS u-w-Pert float" << endl;
    for(int i = 0; i < im; i++){
        for(int k = 0; k < km; k++){
            Impact_vtk_longal_File << (u.x[i][j_longal][k] - u_atm.x[i][j_longal][k]) * a_0
                << " " << y << " " << (w.x[i][j_longal][k] - w_atm.x[i][j_longal][k]) * a_0 << endl;
        }
    }

    Impact_vtk_longal_File.close();
    cout << "   File:  " << "[" << bathymetry_name << "]_Yuc_longal_" 
        << j_longal << "_" << n << ".vtk" 
        << "  has been written to Directory:  " << output_path << endl;
    return;
}

