// =============================================================================
// Makes CLUMPY v3.1.1 place the drawn clumps in a TRIAXIAL Milky Way halo.
//
// With gMW_TRIAXIAL_IS=1, stock CLUMPY uses the triaxial shape for the smooth
// halo and for the NUMBER of clumps to draw, but dpdv_xyz() (src/clumps.cc),
// which gives the clump POSITIONS, always uses the spherical radius. This file
// replaces that one function; with gMW_TRIAXIAL_IS=0 it does the same as stock.
//
// Build:  g++ -O1 -shared -fPIC -o libclumpy_triaxial.so clumpy_triaxial_positions.cc
// Use:    LD_PRELOAD=/path/libclumpy_triaxial.so clumpy -g7 ...
// (slurm/clumpy_g7_new20.sbatch does both.)
// =============================================================================
#include <cmath>
#include <cstdio>

// Symbols provided by CLUMPY's own library
extern bool   gMW_TRIAXIAL_IS;
extern double gMW_TRIAXIAL_AXES[3];
extern double gMW_TRIAXIAL_ROTANGLES[3];
double get_riso_triaxial(double x[3], double semi_axes[3], double euler_deg[3]);
void   rho(double &r, double par[6], double &res);

double dpdv_xyz(double *x, double par_dpdv[8])
{
   static bool announced = false;
   if (!announced) {
      announced = true;
      printf("\n[triaxial-positions] active, gMW_TRIAXIAL_IS=%d\n", (int)gMW_TRIAXIAL_IS);
      fflush(stdout);
   }
   double r;
   if (gMW_TRIAXIAL_IS) {
      double y[3] = {x[0], x[1], x[2]};   // get_riso_triaxial() rotates its argument in place
      r = get_riso_triaxial(y, gMW_TRIAXIAL_AXES, gMW_TRIAXIAL_ROTANGLES);
   } else
      r = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);

   if (r > par_dpdv[6]) return 0.;
   double res = 0.;
   rho(r, par_dpdv, res);
   return res;
}
