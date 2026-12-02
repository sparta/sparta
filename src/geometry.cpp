/* ----------------------------------------------------------------------
   SPARTA - Stochastic PArallel Rarefied-gas Time-accurate Analyzer
   http://sparta.github.io
   Steve Plimpton, sjplimp@gmail.com, Michael Gallis, magalli@sandia.gov
   Sandia National Laboratories

   Copyright (2014) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level SPARTA directory.
------------------------------------------------------------------------- */

#include "geometry.h"
#include "math_extra.h"

#define MIN(A,B) ((A) < (B)) ? (A) : (B)
#define MAX(A,B) ((A) > (B)) ? (A) : (B)

#define EPSSQ 1.0e-16
#define EPSRECOIL 1.0e-8    // tangential/normal impulse ratio treated as 0
#define EPSSQNEG -1.0e-16
#define EPSSELF 1.0e-6
#define EPSTIME 1.0e-16
#define NOFACE -1           // outface value matching no cell face
#define EPSREFINE 1.0e-15   // converged hit-fraction Newton step
#define MAXREFINE 10        // iteration cap for the same
#define MAXREENTRY 60       // iteration cap for a curved-path re-entry

enum{OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN};    // same as Update

namespace Geometry {

/* ----------------------------------------------------------------------
   compute whether line intersects an orthogonal 2d quad cell
   intersection is defined as
     any line pt (interior, vertex) in common with
     any quad pt (interior, edge, vertex)
   v0,v1 and norm = 2 vertices of line and unit normal vec
   lo,hi = opposite corner pts of quad
   return 1 if intersection, else 0
------------------------------------------------------------------------- */

int line_quad_intersect(double *v0, double *v1, double *norm,
                        double *lo, double *hi)
{
  int sum,side;
  double xlo,xhi,ylo,yhi,param;
  double b[3],e[3],point[3];

  xlo = lo[0];
  xhi = hi[0];
  ylo = lo[1];
  yhi = hi[1];

  // if either of line vertices are inside quad, intersection
  // use <= and >= so touching quad surface is same as inside it
  // important to do this test first, b/c whichside test can be epsilon off

  if (v0[0] >= xlo && v0[0] <= xhi && v0[1] >= ylo && v0[1] <= yhi) return 1;
  if (v1[0] >= xlo && v1[0] <= xhi && v1[1] >= ylo && v1[1] <= yhi) return 1;

  // if all 4 quad pts are on same side of line, no intersection

  sum = whichside(v0,norm,xlo,ylo,0.0);
  sum += whichside(v0,norm,xhi,ylo,0.0);
  sum += whichside(v0,norm,xlo,yhi,0.0);
  sum += whichside(v0,norm,xhi,yhi,0.0);

  if (sum == 4 || sum == -4) return 0;

  // test 4 quad edges for intersection with line
  // b,e = begin/end of quad edge line segment

  b[0] = xlo;   b[1] = ylo;   b[2] = 0.0;
  e[0] = xhi;   e[1] = ylo;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = 0.0;
  e[0] = xhi;   e[1] = yhi;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = yhi;   b[2] = 0.0;
  e[0] = xlo;   e[1] = yhi;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = 0.0;
  e[0] = xlo;   e[1] = ylo;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,point,param,side)) return 1;

  return 0;
}

/* ----------------------------------------------------------------------
   compute any intersection of edges of orthogonal 2d quad cell with a line
   line interior to quad cell has no intersection
   v0,v1 and norm = 2 vertices of line and unit normal vec
   lo,hi = opposite corner pts of quad
   return 1 if intersection, else 0
   return xc = intersection point if there is one
------------------------------------------------------------------------- */

int quad_line_intersect_point(double *v0, double *v1, double *norm,
                              double *lo, double *hi, double *xc)
{
  int side;
  double xlo,xhi,ylo,yhi,param;
  double b[3],e[3];

  xlo = lo[0];
  xhi = hi[0];
  ylo = lo[1];
  yhi = hi[1];

  // test 4 quad edges for intersection with line
  // b,e = begin/end of quad edge line segment

  b[0] = xlo;   b[1] = ylo;   b[2] = 0.0;
  e[0] = xhi;   e[1] = ylo;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = 0.0;
  e[0] = xhi;   e[1] = yhi;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = yhi;   b[2] = 0.0;
  e[0] = xlo;   e[1] = yhi;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = 0.0;
  e[0] = xlo;   e[1] = ylo;   e[2] = 0.0;
  if (line_line_intersect(b,e,v0,v1,norm,xc,param,side)) return 1;

  return 0;
}

/* ----------------------------------------------------------------------
   compute whether line touches iface of orthogonal 2d quad cell
   touch is defined as
     line end pt = any face pt (edge, vertex)
   v0,v1 = 2 vertices of line
   iface = 0 to 3 = XLO,XHI,YLO,YHI
   lo,hi = opposite corner pts of quad
   return 1 if touches, else 0
------------------------------------------------------------------------- */

int line_touch_quad_face(double *v0, double *v1, int iface,
                         double *lo, double *hi)
{
  // value = position of face

  int dim = iface / 2;
  int other = dim ? 0 : 1;
  double value = iface % 2 ? hi[dim] : lo[dim];

  // check if either line vertex is within face

  if (v0[dim] == value) {
    if (v0[other] >= lo[other] && v0[other] <= hi[other]) return 1;
  }
  if (v1[dim] == value) {
    if (v1[other] >= lo[other] && v1[other] <= hi[other]) return 1;
  }

  return 0;
}

/* ----------------------------------------------------------------------
   compute whether triangle intersects an orthogonal 3d hex cell
   intersection is defined as
     any triangle pt (interior, edge, vertex) in common with
     any hex pt (interior, face, edge, vertex)
   v0,v1,v2 and norm = 3 vertices of triangle and unit normal vec
   lo,hi = opposite corner pts of hex
   return 1 if intersection, else 0
------------------------------------------------------------------------- */

int tri_hex_intersect(double *v0, double *v1, double *v2, double *norm,
                      double *lo, double *hi)
{
  int sum,side;
  double xlo,xhi,ylo,yhi,zlo,zhi,param;
  double b[3],e[3],h0[3],h1[3],h2[3],h3[3],n[3],point[3];

  xlo = lo[0];
  xhi = hi[0];
  ylo = lo[1];
  yhi = hi[1];
  zlo = lo[2];
  zhi = hi[2];

  // if any of 3 tri vertices are inside hex, intersection
  // use <= and >= so touching hex surface is same as inside it
  // important to do this test first, b/c whichside test can be epsilon off

  if (v0[0] >= xlo && v0[0] <= xhi && v0[1] >= ylo && v0[1] <= yhi &&
      v0[2] >= zlo && v0[2] <= zhi) return 1;

  if (v1[0] >= xlo && v1[0] <= xhi && v1[1] >= ylo && v1[1] <= yhi &&
      v1[2] >= zlo && v1[2] <= zhi) return 1;

  if (v2[0] >= xlo && v2[0] <= xhi && v2[1] >= ylo && v2[1] <= yhi &&
      v2[2] >= zlo && v2[2] <= zhi) return 1;

  // if all 8 hex pts are on same side of tri plane, no intersection

  sum = whichside(v0,norm,xlo,ylo,zlo);
  sum += whichside(v0,norm,xhi,ylo,zlo);
  sum += whichside(v0,norm,xlo,yhi,zlo);
  sum += whichside(v0,norm,xhi,yhi,zlo);
  sum += whichside(v0,norm,xlo,ylo,zhi);
  sum += whichside(v0,norm,xhi,ylo,zhi);
  sum += whichside(v0,norm,xlo,yhi,zhi);
  sum += whichside(v0,norm,xhi,yhi,zhi);
  if (sum == 8 || sum == -8) return 0;

  // test 12 hex edges for intersection with tri
  // b,e = begin/end of hex edge line segment

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = ylo;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zhi;
  e[0] = xhi;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zhi;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xlo;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zhi;
  e[0] = xlo;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zhi;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xlo;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zlo;
  e[0] = xlo;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  b[0] = xhi;   b[1] = yhi;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,point,param,side)) return 1;

  // test 3 tri edges for intersection with 6 faces of hex
  // h0,h1,h2,h3 = 4 corner pts of hex face
  // n = normal to xyz faces, depends on vertex ordering
  // each face is treated as 2 triangles -> 6 tests per face

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xlo;  h1[1] = yhi;  h1[2] = zlo;
  h2[0] = xlo;  h2[1] = yhi;  h2[2] = zhi;
  h3[0] = xlo;  h3[1] = ylo;  h3[2] = zhi;
  n[0]  = 1.0;  n[1]  = 0.0;  n[2]  = 0.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  h0[0] = h1[0] = h2[0] = h3[0] = xhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xhi;  h1[1] = ylo;  h1[2] = zlo;
  h2[0] = xhi;  h2[1] = ylo;  h2[2] = zhi;
  h3[0] = xlo;  h3[1] = ylo;  h3[2] = zhi;
  n[0]  = 0.0;  n[1]  = -1.0;  n[2]  = 0.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  h0[1] = h1[1] = h2[1] = h3[1] = yhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xhi;  h1[1] = ylo;  h1[2] = zlo;
  h2[0] = xhi;  h2[1] = yhi;  h2[2] = zlo;
  h3[0] = xlo;  h3[1] = yhi;  h3[2] = zlo;
  n[0]  = 0.0;  n[1]  = 0.0;  n[2]  = 1.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  h0[2] = h1[2] = h2[2] = h3[2] = zhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,point,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,point,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,point,param,side)) return 1;

  return 0;
}

/* ----------------------------------------------------------------------
   compute any intersection of edges/faces of orthogonal 3d hex cell with a tri
   tri interior to quad cell has no intersection
   v0,v1,v2 and norm = 3 vertices of triangle and unit normal vec
   lo,hi = opposite corner pts of hex
   return 1 if intersection, else 0
   return xc = intersection point if there is one
------------------------------------------------------------------------- */

int hex_tri_intersect_point(double *v0, double *v1, double *v2, double *norm,
                            double *lo, double *hi, double *xc)
{
  int side;
  double xlo,xhi,ylo,yhi,zlo,zhi,param;
  double b[3],e[3],h0[3],h1[3],h2[3],h3[3],n[3];

  xlo = lo[0];
  xhi = hi[0];
  ylo = lo[1];
  yhi = hi[1];
  zlo = lo[2];
  zhi = hi[2];

  // test 12 hex edges for intersection with tri
  // b,e = begin/end of hex edge line segment

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = ylo;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zhi;
  e[0] = xhi;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zhi;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xlo;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zlo;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zhi;
  e[0] = xlo;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zhi;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = ylo;   b[2] = zlo;
  e[0] = xlo;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = ylo;   b[2] = zlo;
  e[0] = xhi;   e[1] = ylo;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xlo;   b[1] = yhi;   b[2] = zlo;
  e[0] = xlo;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  b[0] = xhi;   b[1] = yhi;   b[2] = zlo;
  e[0] = xhi;   e[1] = yhi;   e[2] = zhi;
  if (line_tri_intersect(b,e,v0,v1,v2,norm,xc,param,side)) return 1;

  // test 3 tri edges for intersection with 6 faces of hex
  // h0,h1,h2,h3 = 4 corner pts of hex face
  // n = normal to xyz faces, depends on vertex ordering
  // each face is treated as 2 triangles -> 6 tests per face

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xlo;  h1[1] = yhi;  h1[2] = zlo;
  h2[0] = xlo;  h2[1] = yhi;  h2[2] = zhi;
  h3[0] = xlo;  h3[1] = ylo;  h3[2] = zhi;
  n[0]  = 1.0;  n[1]  = 0.0;  n[2]  = 0.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  h0[0] = h1[0] = h2[0] = h3[0] = xhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xhi;  h1[1] = ylo;  h1[2] = zlo;
  h2[0] = xhi;  h2[1] = ylo;  h2[2] = zhi;
  h3[0] = xlo;  h3[1] = ylo;  h3[2] = zhi;
  n[0]  = 0.0;  n[1]  = -1.0;  n[2]  = 0.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  h0[1] = h1[1] = h2[1] = h3[1] = yhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  h0[0] = xlo;  h0[1] = ylo;  h0[2] = zlo;
  h1[0] = xhi;  h1[1] = ylo;  h1[2] = zlo;
  h2[0] = xhi;  h2[1] = yhi;  h2[2] = zlo;
  h3[0] = xlo;  h3[1] = yhi;  h3[2] = zlo;
  n[0]  = 0.0;  n[1]  = 0.0;  n[2]  = 1.0;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  h0[2] = h1[2] = h2[2] = h3[2] = zhi;

  if (line_tri_intersect(v0,v1,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h1,h2,n,xc,param,side) ||
      line_tri_intersect(v0,v1,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v1,v2,h0,h2,h3,n,xc,param,side) ||
      line_tri_intersect(v2,v0,h0,h2,h3,n,xc,param,side)) return 1;

  return 0;
}

/* ----------------------------------------------------------------------
   compute whether triangle touches iface of orthogonal 3d hex cell
   touch is defined as
     triangle corner pt = any face pt (interior, edge, vertex)
   v0,v1,v2 = 3 vertices of triangle
   iface = 0 to 5 = XLO,XHI,YLO,YHI,ZLO,ZHI
   lo,hi = opposite corner pts of quad
   return 1 if touches, else 0
------------------------------------------------------------------------- */

int tri_touch_hex_face(double *v0, double *v1, double *v2, int iface,
                       double *lo, double *hi)
{
  // value = position of face

  int dim = iface / 2;
  int other1,other2;
  if (dim == 0) {
    other1 = 1; other2 = 2;
  } else if (dim == 1) {
    other1 = 0; other2 = 2;
  } else if (dim == 2) {
    other1 = 0; other2 = 1;
  }
  double value = iface % 2 ? hi[dim] : lo[dim];

  // check if any triangle vertex is within face

  if (v0[dim] == value) {
    if (v0[other1] >= lo[other1] && v0[other1] <= hi[other1] &&
        v0[other2] >= lo[other2] && v0[other2] <= hi[other2]) return 1;
  }
  if (v1[dim] == value) {
    if (v1[other1] >= lo[other1] && v1[other1] <= hi[other1] &&
        v1[other2] >= lo[other2] && v1[other2] <= hi[other2]) return 1;
  }
  if (v2[dim] == value) {
    if (v2[other1] >= lo[other1] && v2[other1] <= hi[other1] &&
        v2[other2] >= lo[other2] && v2[other2] <= hi[other2]) return 1;
  }

  return 0;
}

/* ----------------------------------------------------------------------
   compute whether triangle sits on any face of orthogonal 3d hex cell
   return 0 to 5 = XLO,XHI,YLO,YHI,ZLO,ZHI face
   else return -1
------------------------------------------------------------------------- */

int tri_on_hex_face(double *v0, double *v1, double *v2, double *lo, double *hi)
{
  double vmin[3],vmax[3];

  vmin[0] = MIN(v0[0],v1[0]);
  vmin[0] = MIN(v2[0],vmin[0]);
  vmin[1] = MIN(v0[1],v1[1]);
  vmin[1] = MIN(v2[1],vmin[1]);
  vmin[2] = MIN(v0[2],v1[2]);
  vmin[2] = MIN(v2[2],vmin[2]);

  vmax[0] = MAX(v0[0],v1[0]);
  vmax[0] = MAX(v2[0],vmax[0]);
  vmax[1] = MAX(v0[1],v1[1]);
  vmax[1] = MAX(v2[1],vmax[1]);
  vmax[2] = MAX(v0[2],v1[2]);
  vmax[2] = MAX(v2[2],vmax[2]);

  if (vmin[0] == vmax[0]) {
    if (vmin[0] == lo[0]) return 0;
    if (vmin[0] == hi[0]) return 1;
  }

  if (vmin[1] == vmax[1]) {
    if (vmin[1] == lo[1]) return 2;
    if (vmin[1] == hi[1]) return 3;
  }

  if (vmin[2] == vmax[2]) {
    if (vmin[2] == lo[2]) return 4;
    if (vmin[2] == hi[2]) return 5;
  }

  return -1;
}

/* ----------------------------------------------------------------------
   compute whether triangle edge sits on any face of orthogonal 3d hex cell
   return 0 to 5 = XLO,XHI,YLO,YHI,ZLO,ZHI face
   else return -1
------------------------------------------------------------------------- */

int edge_on_hex_face(double *v0, double *v1, double *lo, double *hi)
{
  double vmin[3],vmax[3];

  vmin[0] = MIN(v0[0],v1[0]);
  vmin[1] = MIN(v0[1],v1[1]);
  vmin[2] = MIN(v0[2],v1[2]);

  vmax[0] = MAX(v0[0],v1[0]);
  vmax[1] = MAX(v0[1],v1[1]);
  vmax[2] = MAX(v0[2],v1[2]);

  if (vmin[0] == vmax[0]) {
    if (vmin[0] == lo[0]) return 0;
    if (vmin[0] == hi[0]) return 1;
  }

  if (vmin[1] == vmax[1]) {
    if (vmin[1] == lo[1]) return 2;
    if (vmin[1] == hi[1]) return 3;
  }

  if (vmin[2] == vmax[2]) {
    if (vmin[2] == lo[2]) return 4;
    if (vmin[2] == hi[2]) return 5;
  }

  return -1;
}

/* ----------------------------------------------------------------------
   detect intersection between a directed line segment A and line segment B
   intersection is defined as any A pt (including end pts)
     in common with any B pt (interior,vertex)
   one exception is if both A end pts are on infinite line B,
     then is NOT an intersection
   start,stop = end points of directed line segment A
     A must have non-zero length
   v0,v1 = 2 vertices of line segment B
   norm = unit vector normal to line segment B
     pointing OUTSIDE via right-hand rule
   return TRUE if there is an intersection, else FALSE
   if TRUE also return:
     point = pt of intersection
     param = intersection pt is this fraction along line A (0-1 inclusive)
     side = side of B that was hit = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN
------------------------------------------------------------------------- */

bool line_line_intersect(double *start, double *stop,
                         double *v0, double *v1, double *norm,
                         double *point, double &param, int &side, int)
{
  double vec[3],start2stop[3],edge[3],pvec[3];

  // if start,stop are on same side of line B, no intersection
  // if start,stop are both on infinite line B, no intersection

  MathExtra::sub3(start,v0,vec);
  double dotstart = MathExtra::dot3(norm,vec);
  MathExtra::sub3(stop,v0,vec);
  double dotstop = MathExtra::dot3(norm,vec);

  if (dotstart < 0.0 && dotstop < 0.0) return false;
  if (dotstart > 0.0 && dotstop > 0.0) return false;
  if (dotstart == 0.0 && dotstop == 0.0) return false;

  // param = parametric distance from start to stop
  //   at which line B is intersected
  // param = must be 0.0 to 1.0 inclusive, else no intersection

  MathExtra::sub3(v0,start,vec);
  MathExtra::sub3(stop,start,start2stop);
  param = MathExtra::dot3(norm,vec) / MathExtra::dot3(norm,start2stop);

  if (param < 0.0 || param > 1.0) return false;

  // point = intersection pt with line B

  point[0] = start[0] + param * start2stop[0];
  point[1] = start[1] + param * start2stop[1];
  point[2] = 0.0;

  // test if intersection pt is inside line B
  // edge = line B vector from v0 to v1
  // pvec = vector from either line B vertex to intersection point
  // if dot product of edge with pvec < or > 0.0 for each pvec,
  //   intersection point is outside line B
  // use EPSSQ and EPSSQNEG instead of 0.0 for following case:
  //   intersection pt is on line end pt where 2 lines come together
  //   want it to detect collision with at least one of lines
  //   point can be epsilon away from end pt
  //   this leads to pvec being epsilon vec in opposite dirs for 2 lines
  //   this can lead to dot3() being negative espilon^2 for both lines,
  //     depending on direction of 2 lines
  //   thus this can lead to no collision with either line
  //   typical observed dot values were 1.0e-18, so use EPSSQ = 1.0e-16
  // NOTE: EPSSQ and EPSSQNEG are not normalized to size of line
  //   this means the test is not robust for lines of widely varying size
  //   better test would be something like EPS * line-length

  MathExtra::sub3(v1,v0,edge);
  MathExtra::sub3(point,v0,pvec);
  if (MathExtra::dot3(edge,pvec) < EPSSQNEG) return false;
  MathExtra::sub3(point,v1,pvec);
  if (MathExtra::dot3(edge,pvec) > EPSSQ) return false;

  // there is a valid intersection with line B
  // set side to ONSURF, OUTSIDE, or INSIDE
  // if start point is inside or outside then side = same
  // if particle started on line B, side = ONSURF OUT/IN based on dotstop

  if (dotstart < 0.0) side = INSIDE;
  else if (dotstart > 0.0) side = OUTSIDE;
  else if (dotstop > 0.0) side = ONSURF2OUT;
  else side = ONSURF2IN;

  return true;
}

/* ----------------------------------------------------------------------
   helpers for intersection of a particle path with a moving rigid body
   the body translates at constant vcm and rotates at constant omega
     about its center-of-mass over the course of one timestep
   time T is measured from the start of the step, when the body's
     line/tri elements are at their stored positions
   body COM position: xcm(T) = xcm0 + vcm*T
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   map space-frame point PT at time T into the frame where the body
     is at its start-of-step configuration
   Y = R(-omega*T) (PT - xcm(T)) + xcm0, exact rotation via quaternion
------------------------------------------------------------------------- */

static void body_frame_point(double *pt, double t,
                             double *xcm0, double *vcm, double *omega,
                             double *y)
{
  double xcmt[3],delta[3],axis[3],q[4];
  double rot[3][3];

  xcmt[0] = xcm0[0] + vcm[0]*t;
  xcmt[1] = xcm0[1] + vcm[1]*t;
  xcmt[2] = xcm0[2] + vcm[2]*t;
  MathExtra::sub3(pt,xcmt,delta);

  double wmag = MathExtra::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtra::axisangle_to_quat(axis,-angle,q);
    MathExtra::quat_to_mat(q,rot);
    double dnew[3];
    MathExtra::matvec(rot,delta,dnew);
    MathExtra::add3(xcm0,dnew,y);
  } else {

    // pure translation: y = pt - vcm*t exactly, without the
    //   round-off of subtracting and re-adding the COM position

    y[0] = pt[0] - vcm[0]*t;
    y[1] = pt[1] - vcm[1]*t;
    y[2] = pt[2] - vcm[2]*t;
  }
}

/* ----------------------------------------------------------------------
   rotate start-of-step body vector VEC into the space frame at time T
------------------------------------------------------------------------- */

static void space_frame_vector(double *vec, double t, double *omega,
                               double *result)
{
  double axis[3],q[4];
  double rot[3][3];

  double wmag = MathExtra::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtra::axisangle_to_quat(axis,angle,q);
    MathExtra::quat_to_mat(q,rot);
    MathExtra::matvec(rot,vec,result);
  } else {
    result[0] = vec[0];
    result[1] = vec[1];
    result[2] = vec[2];
  }
}

/* ----------------------------------------------------------------------
   map the two endpoints of one particle path into the frame where the
     body is frozen at its start-of-step configuration
   the mapping depends only on the path and on the body motion, not on
     which element is being tested, so the caller does this once per path
     per body and hands the result to every moving-surf test against that
     body in the cell, instead of repeating it for each element
------------------------------------------------------------------------- */

void body_frame_path(double *start, double *stop, double t0, double tsub,
                     double *xcm0, double *vcm, double *omega,
                     double *y0, double *y1)
{
  body_frame_point(start,t0,xcm0,vcm,omega,y0);
  body_frame_point(stop,t0+tsub,xcm0,vcm,omega,y1);
}

/* ----------------------------------------------------------------------
   same mapping as body_frame_point(), and also the time derivative of
     the mapped position, for the refinement below
   u = velocity of the particle relative to the body = v - vcm
   the mapped path is y(t) = xcm0 + R(-omega t) D(t) with
     D(t) = pt(t) - xcm(t), whose derivative is
     dy/dt = R(-omega t) (u - omega x D)
------------------------------------------------------------------------- */

static void body_frame_state(double *pt, double *u, double t,
                             double *xcm0, double *vcm, double *omega,
                             double *y, double *dy)
{
  double xcmt[3],delta[3],rel[3],wxd[3];
  double axis[3],q[4],dnew[3];
  double rot[3][3];

  xcmt[0] = xcm0[0] + vcm[0]*t;
  xcmt[1] = xcm0[1] + vcm[1]*t;
  xcmt[2] = xcm0[2] + vcm[2]*t;
  MathExtra::sub3(pt,xcmt,delta);

  MathExtra::cross3(omega,delta,wxd);
  MathExtra::sub3(u,wxd,rel);

  double wmag = MathExtra::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtra::axisangle_to_quat(axis,-angle,q);
    MathExtra::quat_to_mat(q,rot);
    MathExtra::matvec(rot,delta,dnew);
    MathExtra::add3(xcm0,dnew,y);
    MathExtra::matvec(rot,rel,dy);
  } else {
    y[0] = pt[0] - vcm[0]*t;
    y[1] = pt[1] - vcm[1]*t;
    y[2] = pt[2] - vcm[2]*t;
    dy[0] = rel[0];
    dy[1] = rel[1];
    dy[2] = rel[2];
  }
}

/* ----------------------------------------------------------------------
   refine the hit fraction of a collision with a moving body element,
     on the exact mapped particle path
   the chord test intersects the frozen element with the straight
     segment between the two exactly mapped path endpoints, but the
     mapped path is not straight: seen from the body the particle is
     deflected by the centrifugal term omega x (omega x D) and by the
     Coriolis term 2 omega x u, so the chord departs from it by up to
       (1/8)(omega tsub)^2 |D| + (1/4)(omega tsub)(|u| tsub)
     the second term is only first order in the rotation per step, and
     for a gas particle (relative speed >> surface speed omega |D|) it
     is the larger one, so a hit whose approach is oblique to the
     element is mis-timed by a fraction ~ (omega tsub)/4 of the step
   f(h) = normal distance of the exactly mapped particle position from
     the plane of the element.  f(0) and f(1) are exactly the two values
     the chord interpolates, so whenever the chord crosses the plane
     within the step so does the exact path, and the root is bracketed
     by the ends of the path
   Newton iteration with a bisection safeguard, seeded with the chord
     fraction, converges to machine precision in 2 to 4 iterations for a
     rotation per step within the 0.1 radian guidance
   only the fraction is refined, and only where the chord test already
     found a hit.  which element is hit, and the side of the relative
     approach, are left to the chord test: the chord is one segment
     tested against every element of the body, so it sees a watertight
     body as watertight and cannot leak a particle into its interior,
     and it agrees with the exact path on the side of an element the
     particle ends the step on.  what the chord gets wrong is where
     between the endpoints the crossing happens, which is what is
     refined here
   param is updated in place, so the hit point, the hit time, and the
     normal and wall velocity at the hit, all of which the caller
     derives from it, follow the exact mapped path
------------------------------------------------------------------------- */

static void refine_moving_param(double *start, double *stop,
                                double t0, double tsub,
                                double *v0, double *norm,
                                double *xcm0, double *vcm, double *omega,
                                double *y0, double *y1, double &param)
{
  double x[3],y[3],dy[3],u[3],delta[3];

  // the mapped path of a body which does not rotate is exactly a chord

  if (omega[0] == 0.0 && omega[1] == 0.0 && omega[2] == 0.0) return;
  if (tsub == 0.0) return;
  if (param <= 0.0 || param >= 1.0) return;

  // f at the two ends of the path, from the already mapped endpoints

  MathExtra::sub3(y0,v0,delta);
  double f0 = MathExtra::dot3(delta,norm);
  MathExtra::sub3(y1,v0,delta);
  double f1 = MathExtra::dot3(delta,norm);

  // leave the chord fraction alone if the path starts or ends on the
  //   plane of the element, or does not cross it within the step
  //   (a path which grazes the element crosses it twice, or not at all,
  //   and a chord cannot resolve either case)

  if (f0 == 0.0 || f1 == 0.0) return;
  if ((f0 > 0.0) == (f1 > 0.0)) return;

  u[0] = (stop[0]-start[0])/tsub - vcm[0];
  u[1] = (stop[1]-start[1])/tsub - vcm[1];
  u[2] = (stop[2]-start[2])/tsub - vcm[2];

  double lo = 0.0;
  double hi = 1.0;
  double h = param;

  for (int iter = 0; iter < MAXREFINE; iter++) {
    x[0] = start[0] + h*(stop[0]-start[0]);
    x[1] = start[1] + h*(stop[1]-start[1]);
    x[2] = start[2] + h*(stop[2]-start[2]);
    body_frame_state(x,u,t0+h*tsub,xcm0,vcm,omega,y,dy);
    MathExtra::sub3(y,v0,delta);
    double f = MathExtra::dot3(delta,norm);
    if (f == 0.0) break;

    // keep the root bracketed, so a Newton step which leaves the
    //   bracket (a nearly tangential path) can fall back on bisection

    if ((f > 0.0) == (f0 > 0.0)) lo = h;
    else hi = h;

    double df = tsub*MathExtra::dot3(dy,norm);
    if (df == 0.0) {
      h = 0.5*(lo+hi);
      continue;
    }

    // the Newton step is tested for convergence before it is clamped to
    //   the bracket: h is an endpoint of the bracket as of the update
    //   just made, so a converged step, which leaves h where it is,
    //   would otherwise be read as leaving the bracket and be thrown
    //   away for a bisection

    double dh = -f/df;
    if (fabs(dh) <= EPSREFINE) {
      h += dh;
      break;
    }

    double hnew = h + dh;
    if (hnew <= lo || hnew >= hi) hnew = 0.5*(lo+hi);
    h = hnew;
  }

  param = h;
}

/* ----------------------------------------------------------------------
   find a re-entry into a moving body element which the chord test
     cannot see, for a particle path which starts on the surface of the
     body, i.e. a particle the body has just reflected
   seen from a rotating body the particle path is curved: the Coriolis
     term 2 omega x u bends a particle moving at speed u relative to the
     body by up to 2 |omega| |u|, so a particle which leaves the surface
     with a normal speed below about |omega| |u| tsub can be bent back
     across the surface within the same step.  the chord through the
     mapped path endpoints then starts on the surface and runs inside the
     body, crossing no element, and the particle ends the step inside the
     body.  it can re-enter through the element it left, or through a
     neighbor whose plane the curved path crosses twice, out beyond the
     shared edge and back in, while the chord does not cross it at all
   the caller only asks for paths which start on this body's surface and
     whose mapped end lies behind the plane of the element just hit; a
     departing path can only get there by curving back, so this is rare
     (about 1e-4 of the reflections from a body spinning at 0.01 to 0.02
     radian per step), and the exact work below is done only then
   f(h) = normal distance of the exactly mapped particle position from
     the plane of the element, h = fraction of the path
   an inward crossing needs f(1) < 0 and f > 0 somewhere before it.  a
     cubic Hermite model of f, from its exact values and slopes at the
     two ends of the path, locates the outward excursion: the rotation
     per step is small, so f is close to a quadratic and the maximum of
     the model is close to the true one.  f is evaluated exactly there,
     and if it is positive the inward crossing is bracketed between that
     point and the end of the path and found by the same safeguarded
     Newton iteration as refine_moving_param()
   the crossing counts only if the mapped crossing point lies within the
     element: the segment v0-v1 in 2d (v2 = NULL), the triangle v0-v1-v2
     with outward normal (v1-v0) x (v2-v0) in 3d
   return true and the hit fraction h of the path if so
------------------------------------------------------------------------- */

static bool moving_reentry(double *start, double *stop,
                           double t0, double tsub,
                           double *v0, double *v1, double *v2, double *norm,
                           double *xcm0, double *vcm, double *omega,
                           double *y0, double *y1, double &h)
{
  double x[3],y[3],dy[3],u[3],delta[3];

  if (omega[0] == 0.0 && omega[1] == 0.0 && omega[2] == 0.0) return false;
  if (tsub == 0.0) return false;

  MathExtra::sub3(y1,v0,delta);
  double f1 = MathExtra::dot3(delta,norm);
  if (f1 >= 0.0) return false;
  MathExtra::sub3(y0,v0,delta);
  double f0 = MathExtra::dot3(delta,norm);

  u[0] = (stop[0]-start[0])/tsub - vcm[0];
  u[1] = (stop[1]-start[1])/tsub - vcm[1];
  u[2] = (stop[2]-start[2])/tsub - vcm[2];

  // slopes df/dh at the two ends of the path

  body_frame_state(start,u,t0,xcm0,vcm,omega,y,dy);
  double g0 = tsub*MathExtra::dot3(dy,norm);
  body_frame_state(stop,u,t0+tsub,xcm0,vcm,omega,y,dy);
  double g1 = tsub*MathExtra::dot3(dy,norm);

  // Hermite model p(h) = f0 + g0 h + a2 h^2 + a3 h^3
  // its largest value on [0,1) is at h = 0 or at a root of
  //   p'(h) = g0 + 2 a2 h + 3 a3 h^2 inside (0,1)
  // a maximum at h = 0 with f0 > 0 is a single crossing, which the chord
  //   test already finds, so only an interior maximum is of interest

  double a2 = 3.0*(f1-f0) - 2.0*g0 - g1;
  double a3 = 2.0*(f0-f1) + g0 + g1;

  double roots[2];
  int nroot = 0;
  if (a3 == 0.0) {
    if (a2 != 0.0) roots[nroot++] = -0.5*g0/a2;
  } else {
    double disc = a2*a2 - 3.0*a3*g0;
    if (disc >= 0.0) {
      double sq = sqrt(disc);
      roots[nroot++] = (-a2 + sq) / (3.0*a3);
      roots[nroot++] = (-a2 - sq) / (3.0*a3);
    }
  }

  double hm = 0.0;
  double pm = f0;
  for (int k = 0; k < nroot; k++) {
    double r = roots[k];
    if (r <= 0.0 || r >= 1.0) continue;
    double p = f0 + r*(g0 + r*(a2 + r*a3));
    if (p > pm) {
      hm = r;
      pm = p;
    }
  }
  if (hm == 0.0) return false;

  // exact f at the model's maximum

  x[0] = start[0] + hm*(stop[0]-start[0]);
  x[1] = start[1] + hm*(stop[1]-start[1]);
  x[2] = start[2] + hm*(stop[2]-start[2]);
  body_frame_state(x,u,t0+hm*tsub,xcm0,vcm,omega,y,dy);
  MathExtra::sub3(y,v0,delta);
  double fm = MathExtra::dot3(delta,norm);
  if (fm <= 0.0) return false;

  // inward crossing bracketed by f(hm) > 0 > f(1)
  // Newton from the secant estimate, bisection when a step leaves the
  //   bracket; bisection alone reaches round-off in MAXREENTRY steps

  double lo = hm;
  double hi = 1.0;
  double hh = hm + (1.0-hm)*fm/(fm-f1);

  for (int iter = 0; iter < MAXREENTRY; iter++) {
    x[0] = start[0] + hh*(stop[0]-start[0]);
    x[1] = start[1] + hh*(stop[1]-start[1]);
    x[2] = start[2] + hh*(stop[2]-start[2]);
    body_frame_state(x,u,t0+hh*tsub,xcm0,vcm,omega,y,dy);
    MathExtra::sub3(y,v0,delta);
    double f = MathExtra::dot3(delta,norm);
    if (f == 0.0) break;
    if (f > 0.0) lo = hh;
    else hi = hh;

    double df = tsub*MathExtra::dot3(dy,norm);
    double hnew = (df != 0.0) ? hh - f/df : 0.5*(lo+hi);
    if (fabs(hnew-hh) <= EPSREFINE) {
      hh = hnew;
      break;
    }
    if (hnew <= lo || hnew >= hi) hnew = 0.5*(lo+hi);
    if (hi-lo <= EPSREFINE) {
      hh = hnew;
      break;
    }
    hh = hnew;
  }

  // mapped crossing point, and whether it lies within the element

  x[0] = start[0] + hh*(stop[0]-start[0]);
  x[1] = start[1] + hh*(stop[1]-start[1]);
  x[2] = start[2] + hh*(stop[2]-start[2]);
  body_frame_point(x,t0+hh*tsub,xcm0,vcm,omega,y);

  if (v2 == nullptr) {
    double e[3];
    MathExtra::sub3(v1,v0,e);
    MathExtra::sub3(y,v0,delta);
    double len2 = e[0]*e[0] + e[1]*e[1];
    double s = (delta[0]*e[0] + delta[1]*e[1]) / len2;
    if (s < 0.0 || s > 1.0) return false;
  } else {
    double e[3],c[3];
    double *a[3] = {v0,v1,v2};
    for (int k = 0; k < 3; k++) {
      double *p = a[k];
      double *q = a[(k+1)%3];
      MathExtra::sub3(q,p,e);
      MathExtra::sub3(y,p,delta);
      MathExtra::cross3(e,delta,c);
      if (MathExtra::dot3(c,norm) < 0.0) return false;
    }
  }

  h = hh;
  return true;
}

/* ----------------------------------------------------------------------
   detect intersection between the path of a moving particle and
     a line segment which is part of a moving rigid body
   start,stop = particle path endpoints at times T0 and T0+TSUB
     stop is the same endpoint the caller uses for static surf tests,
     i.e. already clipped to the cell face the path exits through,
     so a body face lying exactly on a cell boundary is tested against
     the identical path segment and cannot be tunneled through
   t0,tsub = path extends from time T0 to time T0+TSUB
   v0,v1,norm = line segment end pts and outward normal at their
     start-of-step positions
   xcm0,vcm,omega = body COM at start of step, its velocity,
     and the body angular velocity
   y0,y1 = the path endpoints already mapped into the frame where the
     body is static at its start-of-step configuration, from
     body_frame_path(); they depend on the path and the body, not on
     the element, so the caller shares them across the body's elements
     in 2d the caller sets their z to exactly zero, as the static line
     test expects of its path endpoints
   reentry = 1 if the path starts on this body's surface and its mapped
     end lies behind the plane of the element just hit, i.e. the path
     has curved back towards the body; set once per path by the caller
   method: use the static line_line_intersect() on the chord through the
     mapped points
   exact for a translating body; for a rotating body the mapped path is
     curved, and the chord through its endpoints mis-times the crossing
     by a fraction of the step which is first order in the rotation per
     step (see refine_moving_param(), which corrects it), and misses a
     re-entry of a path starting on the surface (see moving_reentry(),
     which finds it when reentry is set)
   a nearly stationary particle swept over by an advancing surf IS
     detected, since the mapped path reflects the relative motion
   return TRUE if there is an intersection, else FALSE
   if TRUE also return:
     point = space-frame pt of intersection on the particle path
     nhit = outward normal of the line segment at the time of the hit
     vwall = velocity of the body surface at the hit point
     param = hit is this fraction of the path from T0 to T0+TSUB
     side = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN for the
       particle/body relative motion
------------------------------------------------------------------------- */

bool line_line_moving_intersect(double *start, double *stop,
                                double t0, double tsub,
                                double *v0, double *v1, double *norm,
                                double *xcm0, double *vcm, double *omega,
                                double *y0, double *y1, int reentry,
                                double *point, double *nhit, double *vwall,
                                double &param, int &side)
{
  double yc[3];

  bool hit = line_line_intersect(y0,y1,v0,v1,norm,yc,param,side);

  // the chord is only a first-order-accurate stand-in for the mapped
  //   path of a rotating body: refine the hit fraction on the exact
  //   mapped path before deriving anything from it

  if (hit)
    refine_moving_param(start,stop,t0,tsub,v0,norm,xcm0,vcm,omega,
                        y0,y1,param);

  // a path which starts on this body's surface and curves back into it
  //   can re-enter where the chord sees no crossing, see moving_reentry()

  double hre;
  if (reentry && moving_reentry(start,stop,t0,tsub,v0,v1,nullptr,norm,
                                xcm0,vcm,omega,y0,y1,hre) &&
      (!hit || side != OUTSIDE || hre < param)) {
    hit = true;
    param = hre;
    side = OUTSIDE;
  }

  if (!hit) return false;

  // thit = time of collision measured from start of step
  // hit pt is along the particle's straight space-frame path

  double thit = t0 + param*tsub;
  point[0] = start[0] + param*(stop[0]-start[0]);
  point[1] = start[1] + param*(stop[1]-start[1]);
  point[2] = 0.0;

  // normal at time of hit
  // vwall = velocity of body surface at hit point = vcm + omega x r

  space_frame_vector(norm,thit,omega,nhit);

  double xcmt[3],delta[3];
  xcmt[0] = xcm0[0] + vcm[0]*thit;
  xcmt[1] = xcm0[1] + vcm[1]*thit;
  xcmt[2] = xcm0[2] + vcm[2]*thit;
  MathExtra::sub3(point,xcmt,delta);
  MathExtra::cross3(omega,delta,vwall);
  vwall[0] += vcm[0];
  vwall[1] += vcm[1];
  vwall[2] += vcm[2];

  return true;
}

/* ----------------------------------------------------------------------
   check for axisymmetric move crossing line segment in (x,r) space
   line segment from v1 to v2 in axisymmetry plane
   3d move starting at x with v for tdelta
   outface = exit face if particle hits no surface
     used for special case test if vertical/horiz line segment is on exit face
   solve quadratic eq to determine if curved trajectory intersects line seg
     equivalent to straight trajectory intersecting cylindrical surf
   can intersect infinite line 0,1,2 times
     true intersection is at earliest positive time within line segment,
     if all 3 conditions do not hold for 1st collision, can be 2nd collision
   return 1 if yes, 0 if no
   if yes, also return:
     param = fraction of tdelta at collision pt
     xc = x,y position of collision pt in axisymmetry plane
     vc = vy,vz velocity at collision pt in axisymmetry plane
     side = side of line that was hit = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN
------------------------------------------------------------------------- */

bool axi_line_intersect(double tdelta, double *x, double *v,
                        int outface, double *lo, double *hi,
                        double *v1, double *v2, double *norm, int selfflag,
                        double *xc, double *vc, double &param, int &side)
{
  // compute nc = # of collisions with infinite line
  // if 0, return false
  // if 1, set t1
  // if 2, set t1 and t2 with t1 < t2

  int nc;
  double t1,t2;

  // vertical line segment
  // no collision if starting on surface

  if (v1[0] == v2[0]) {
    nc = 1;
    if (outface == 0 && v1[0] == lo[0]) t1 = tdelta;
    else if (outface == 1 && v1[0] == hi[0]) t1 = tdelta;
    else {
      if (v[0] == 0.0) return false;
      t1 = (v1[0] - x[0]) / v[0];
      if (selfflag && t1 == 0.0) return false;
    }

  // horizontal line segment
  // axi_horizontal_line() discards selfflag crossing

  } else if (v1[1] == v2[1]) {
    if (outface == 2 && v1[1] == lo[1]) {
      nc = 1;
      t1 = tdelta;
    } else if (outface == 3 && v1[1] == hi[1]) {
      nc = 1;
      t1 = tdelta;
    } else {
      if (!axi_horizontal_line(tdelta,x,v,v1[1],nc,t1,t2)) return false;
    }

  // general line segment

  } else {
    double x21 = v2[0] - v1[0];
    double y21 = v2[1] - v1[1];
    double x21sq = x21*x21;
    double y21sq = y21*y21;
    double dconst = x21*v1[1] - y21*v1[0];

    double a = x21sq*(v[1]*v[1] + v[2]*v[2]) - y21sq*v[0]*v[0];
    double b = x21sq*x[1]*v[1] - y21sq*x[0]*v[0] - y21*v[0]*dconst;
    double c = x21sq*x[1]*x[1] - y21sq*x[0]*x[0] -
      2.0*y21*x[0]*dconst - dconst*dconst;

    if (a == 0.0) {
      if (b == 0.0) return false;
      nc = 1;
      t1 = t2 = -0.5 * c / b;
    } else {
      double arg = b*b - a*c;
      if (arg < 0.0) return false;
      double sarg = sqrt(arg);
      nc = 2;
      double tone, ttwo;
      if (b > 0.0) {
        tone = (-b - sarg) / a;
        ttwo = c / (-b - sarg);
      } else if (b < 0.0) {
        tone = c / (-b + sarg);
        ttwo = (-b + sarg) / a;
      } else {
        tone = -sarg / a;
        ttwo = sarg / a;
      }
      t1 = MIN(tone,ttwo);
      t2 = MAX(tone,ttwo);
    }
  }

  // if selfflag, particle starts on surf line segment
  // discard crossing at time = 0.0 or +/- epsilon (due to round-off)
  // nc=2 test b/c horizontal line has already discarded this collision pt

  if (selfflag && nc == 2) {
    if (fabs(t1) < fabs(t2)) t1 = t2;
    nc = 1;
  }

  // loop over 1 or 2 possible collision times

  while (1) {

    // check for roundoff issue which can occur when
    //  axisym surf is nearly exactly on grid cell edge
    // round-off in solution to quadratic equation
    //   can cause t1 to be EPSTIME greater than tdelta and miss collision
    // force a collision in this special case by setting t1 = tdelta

    if (t1 > tdelta && (t1-tdelta) < EPSTIME && tdelta > 0.0)
      t1 = tdelta;

    // test for collision time >= 0.0 and <= tdelta

    if (t1 > tdelta) return false;
    if (t1 < 0.0) {
      if (nc == 1) return false;
      t1 = t2;
      nc--;
      continue;
    }

    // NOTE: now doing this test above while loop, to avoid use of EPSSELF
    // if selfflag, discard a collision near time = 0.0
    // since is just a collision due to start on same surf just collided with
    // reset selfflag = 0, so only do this for at most one of two collisions
    // EPSSELF = 1.0e-6 seems to work, or 1.0e-4 and 1.0e-2
    //           1.0e-8 does not unless push collision point to surf (below)

    /*
    if (selfflag && t1/tdelta < EPSSELF) {
      if (nc == 1) return false;
      selfflag = 0;
      t1 = t2;
      nc--;
      continue;
    }
    */

    // set xc[0,1] and vc[1,2] to values in axisymmetric plane
    // if vertical or horizontal surf, insure xc is on it

    xc[0] = x[0] + t1*v[0];
    if (v1[0] == v2[0]) xc[0] = v1[0];
    double ynew = x[1] + t1*v[1];
    double znew = x[2] + t1*v[2];
    xc[1] = sqrt(ynew*ynew + znew*znew);
    if (v1[1] == v2[1]) xc[1] = v1[1];
    xc[2] = 0.0;

    vc[0] = v[0];
    if (xc[1] > 0.0) {
      double rn = ynew / xc[1];
      double wn = znew / xc[1];
      vc[1] = v[1]*rn + v[2]*wn;
      vc[2] = -v[1]*wn + v[2]*rn;
    } else {
      vc[1] = v[1];
      vc[2] = v[2];
    }

    // test that xc is within line segment bounds
    // y-test for vertical line, else x-test

    bool within = true;
    if (v1[0] == v2[0]) {
      if (v1[1] < v2[1]) {
        if (xc[1] < v1[1] || xc[1] > v2[1]) within = false;
      } else {
        if (xc[1] < v2[1] || xc[1] > v1[1]) within = false;
      }
    } else if (v1[0] < v2[0]) {
      if (xc[0] < v1[0] || xc[0] > v2[0]) within = false;
    } else {
      if (xc[0] < v2[0] || xc[0] > v1[0]) within = false;
    }

    if (within) break;
    if (nc == 1) return false;
    t1 = t2;
    nc--;
  }

  // could push collision point onto line segment
  // so that selfflag test above could use smaller EPS
  // could do this with projection operation instead

  /*
  double vec[3];
  MathExtra::sub3(v2,v1,vec);
  double lenbig = MathExtra::len3(vec);
  MathExtra::sub3(xc,v1,vec);
  double lensmall = MathExtra::len3(vec);
  double ratio = lensmall/lenbig;
  xc[0] = v1[0] + ratio*(v2[0]-v1[0]);
  xc[1] = v1[1] + ratio*(v2[1]-v1[1]);
  */

  // there is a valid intersection with line segment
  // set side to OUTSIDE or INSIDE
  // no ONSURF case b/c surface is curved
  //   starting on surf is handled above by selfflag
  // in axisymmetric plane, particle path is also curved
  // regardless of where particle starts, it can hit front or back of surf
  // use velocity vector at collision pt to determine side

  double dot = MathExtra::dot3(norm,vc);
  if (dot < 0.0) side = OUTSIDE;
  else side = INSIDE;

  param = t1/tdelta;
  return true;
}

/* ----------------------------------------------------------------------
   check for an axisymmetric move crossing a moving rigid-body line seg
   a rigid body in an axisymmetric domain is a body of revolution about
     the x axis, so the only motions which preserve that symmetry are
     translation along x and spin about x.  spin maps the surface of
     revolution onto itself, so it does not move the surface at all,
     and the body's geometry only translates along x
   that makes the body frame a Galilean boost along the symmetry axis:
     the particle path is still a straight line in 3d and the element is
     still a surface of revolution about the same axis, so the static
     axisymmetric test applies unchanged in that frame.  no curved-path
     root find and no chord approximation are needed, unlike the 2d and
     3d moving-surf tests
   tdelta = time window for this test, from the start of the path
   x,v = particle position in the axisymmetry plane and its 3d velocity,
     at the start of the window
   dtbody = time from the start of the timestep to the start of the
     window, so the element has translated vcm*dtbody by then
   v1,v2 = element end points at the start of the timestep
   norm = outward element normal, which lies in the (x,r) plane and does
     not change as the body moves
   selfflag = 1 if the particle starts on this element
   vcm,omega = body velocity and angular velocity; only their x
     components are non-zero, by the symmetry argument above
   return 1 if yes, 0 if no
   if yes, also return:
     param = fraction of tdelta at the collision pt
     xc = collision pt in the axisymmetry plane, in the lab frame
     vc = particle velocity at the collision pt, rotated into that plane
     nhit = element normal at the hit
     vwallhit = wall velocity at the hit pt: the body translates along x
       and its spin carries the surface azimuthally at omega_x * r
     side = side of the element that was hit = OUTSIDE or INSIDE
------------------------------------------------------------------------- */

bool axi_line_moving_intersect(double tdelta, double *x, double *v,
                               double dtbody, double *v1, double *v2,
                               double *norm, int selfflag,
                               double *vcm, double *omega,
                               double *xc, double *vc, double *nhit,
                               double *vwallhit, double &param, int &side)
{
  double xb[3],vb[3];

  // boost into the body frame: shift x by the element's displacement so
  //   far and subtract the body velocity.  the radial coordinates and
  //   velocities are untouched, since the boost is along the axis

  xb[0] = x[0] - vcm[0]*dtbody;
  xb[1] = x[1];
  xb[2] = x[2];
  vb[0] = v[0] - vcm[0];
  vb[1] = v[1];
  vb[2] = v[2];

  // outface = NOFACE: the start-on-cell-face special cases in
  //   axi_line_intersect() are for static surfs lying on a cell face,
  //   which a moving element is not, so lo/hi are not used either

  double lo[3],hi[3];
  lo[0] = lo[1] = lo[2] = 0.0;
  hi[0] = hi[1] = hi[2] = 0.0;

  if (!axi_line_intersect(tdelta,xb,vb,NOFACE,lo,hi,v1,v2,norm,selfflag,
                          xc,vc,param,side)) return false;

  // map the collision pt and velocity back to the lab frame
  // the radial parts, and hence side, are the same in both frames:
  //   norm has no azimuthal component, so the normal relative velocity
  //   axi_line_intersect() used to set side is the same either way

  double thit = param*tdelta;
  xc[0] += vcm[0]*(dtbody + thit);
  vc[0] += vcm[0];

  nhit[0] = norm[0];
  nhit[1] = norm[1];
  nhit[2] = norm[2];

  vwallhit[0] = vcm[0];
  vwallhit[1] = 0.0;
  vwallhit[2] = omega[0]*xc[1];

  return true;
}

/* ----------------------------------------------------------------------
   check for axisymmetric move crossing horizontal line in (x,r) space
     not line segment but infinite horizontal line
   called from Update for cell boundary
     just uses first collision, must be within tdelta
     can be called when particle is moving into cell from boundary
     is not called when particle is moving out of cell from boundary (PEXIT)
   called from axi_line_intersect() for special case of horizontal surf
     uses one or two collisions, it will discard collisions outside segment
   horizontal line is at yhoriz
   move starting at x with v for tdelta
   equations: solve for intersetion of line with circle in y,z plane
     line: y = y0 + t*vy; z = t*vz since z0 = 0
     circle: y^2 + z^2 = ylo^2
     solve for t = time or intersection, via quadractic equation
     special case in caller and here when y0 = ylo
     otherwise 0 or 2 intersections of line with circle
     first intersection has to happen within tdelta to be relevant
   return 1 if crosses with 0.0 <= t <= tdelta
   if crosses, also return nc, t1, t2 (can be two collisions)
------------------------------------------------------------------------- */

bool axi_horizontal_line(double tdelta, double *x, double *v,
                         double yhoriz, int &nc, double &t1, double &t2)
{
  double a = v[1]*v[1] + v[2]*v[2];
  if (a == 0.0) return false;
  double b = -v[1]*x[1];
  double arg = yhoriz*yhoriz*a - v[2]*v[2]*x[1]*x[1];
  if (arg < 0.0) return false;
  double sarg = sqrt(arg);
  double c = x[1]*x[1] - yhoriz*yhoriz;

  nc = 2;
  double tone, ttwo;
  if (b > 0.0) {
    ttwo = (b + sarg) / a;
    tone = c / (b + sarg);
  } else if (b < 0.0) {
    tone = (b - sarg) / a;
    ttwo = c / (b - sarg);
  } else {
    tone = -sarg / a;
    ttwo = sarg / a;
  }
  t1 = MIN(tone,ttwo);
  t2 = MAX(tone,ttwo);

  // if particle starts on line,
  // discard crossing at time = 0.0 or +/- epsilon (due to round-off)
  // due to cell crossing or selfflag in axi_line_intersect() caller

  if (x[1] == yhoriz) {
    if (fabs(t1) < fabs(t2)) t1 = t2;
    nc = 1;
  }

  // check for roundoff issue which can occur when
  //  axisym surf is nearly exactly on grid cell edge
  // round-off in solution to quadratic equation
  //   can cause t1 or t2 to be EPSTIME greater than tdelta and miss collision
  // force a collision in this special case by setting t1/t2 = tdelta

  if (t1 > tdelta && (t1-tdelta) < EPSTIME && tdelta > 0.0)
    t1 = tdelta;
  else if (t2 > tdelta && (t2-tdelta) < EPSTIME && tdelta > 0.0)
    t2 = tdelta;

  // require first collision time >= 0.0 and <= tdelta

  if (t1 < 0.0 || t1 > tdelta) {
    if (nc == 1) return false;
    t1 = t2;
    if (t1 < 0.0 || t1 > tdelta) return false;
    nc = 1;
  }

  return true;
}

/* ----------------------------------------------------------------------
   detect intersection between a directed line segment and a triangle
   intersection is defined as any line segment pt (including end pts)
     in common with any triangle pt (interior, edge, vertex)
   one exception is if both line end pts are in plane of triangle,
     then is NOT an intersection
   start,stop = end points of directed line segment, can have zero length
   v0,v1,v2 = 3 vertices of triangle
   norm = unit vector normal to triangle plane
     pointing OUTSIDE via right-hand rule
   return TRUE if there is an intersection, else FALSE
   if TRUE also return:
     point = pt of intersection
     param = intersection pt is this fraction along line (0-1 inclusive)
     side = side of B that was hit = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN
------------------------------------------------------------------------- */

bool line_tri_intersect(double *start, double *stop,
                        double *v0, double *v1, double *v2, double *norm,
                        double *point, double &param, int &side)
{
  double vec[3],start2stop[3],edge[3],pvec[3],xproduct[3];

  // if start,stop are on same side of triangle, no intersection
  // if start,stop are both in plane of triangle, no intersection

  MathExtra::sub3(start,v0,vec);
  double dotstart = MathExtra::dot3(norm,vec);
  MathExtra::sub3(stop,v0,vec);
  double dotstop = MathExtra::dot3(norm,vec);

  if (dotstart < 0.0 && dotstop < 0.0) return false;
  if (dotstart > 0.0 && dotstop > 0.0) return false;
  if (dotstart == 0.0 && dotstop == 0.0) return false;

  // param = parametric distance from start to stop
  //   at which tri plane is intersected
  // force param to be 0.0 to 1.0 inclusive

  MathExtra::sub3(v0,start,vec);
  MathExtra::sub3(stop,start,start2stop);
  param = MathExtra::dot3(norm,vec) / MathExtra::dot3(norm,start2stop);
  param = MAX(param,0.0);
  param = MIN(param,1.0);

  // point = intersection pt with plane of triangle

  point[0] = start[0] + param * start2stop[0];
  point[1] = start[1] + param * start2stop[1];
  point[2] = start[2] + param * start2stop[2];

  // test if intersection pt is inside triangle
  // edge = edge vector of triangle
  // pvec = vector from triangle vertex to intersection point
  // xproduct = cross product of edge with pvec
  // if dot product of xproduct with norm < 0.0 for any of 3 edges,
  //   intersection point is outside tri
  // use EPSSQNEG instead of 0.0 for following case:
  //   intersection pt is on tri edge where 2 tris come together
  //   want it to detect collision with at least one of tris
  //   point can be epsilon away from edge
  //   this leads to xproduct being epsilon vec in opposite dirs for 2 tris
  //   this can lead to dot3() being negative espilon^2 for both tris,
  //     depending on direction of 2 tri norms
  //   thus this can lead to no collision with either tri
  //   typical observed dot values were -1.0e-18, so use EPSSQNEG = -1.0e-16
  // NOTE: EPSSQ and EPSSQNEG are not normalized to size of triangle
  //   this means the test is not robust for tris of widely varying size
  //   better test would be something like EPS * max-edge-length
  //     but that would be expensive to calculate

  MathExtra::sub3(v1,v0,edge);
  MathExtra::sub3(point,v0,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < EPSSQNEG) return false;

  MathExtra::sub3(v2,v1,edge);
  MathExtra::sub3(point,v1,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < EPSSQNEG) return false;

  MathExtra::sub3(v0,v2,edge);
  MathExtra::sub3(point,v2,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < EPSSQNEG) return false;

  // there is a valid intersection with triangle
  // set side to ONSUFR, OUTSIDE, or INSIDE
  // if start point is inside or outside then side = same
  // if particle started on triangle, side = ONSURF OUT/IN based on dotstop

  if (dotstart < 0.0) side = INSIDE;
  else if (dotstart > 0.0) side = OUTSIDE;
  else if (dotstop > 0.0) side = ONSURF2OUT;
  else side = ONSURF2IN;

  return true;
}

/* ----------------------------------------------------------------------
   detect intersection between the path of a moving particle and
     a triangle which is part of a moving rigid body
   same method and args as line_line_moving_intersect(), for 3d
   v0,v1,v2,norm = tri corner pts and outward normal at their
     start-of-step positions
   return TRUE if there is an intersection, else FALSE
   if TRUE also return:
     point = space-frame pt of intersection on the particle path
     nhit = outward normal of the triangle at the time of the hit
     vwall = velocity of the body surface at the hit point
     param = hit is this fraction of the path from T0 to T0+TSUB
     side = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN for the
       particle/body relative motion
------------------------------------------------------------------------- */

bool line_tri_moving_intersect(double *start, double *stop,
                               double t0, double tsub,
                               double *v0, double *v1, double *v2,
                               double *norm,
                               double *xcm0, double *vcm, double *omega,
                               double *y0, double *y1, int reentry,
                               double *point, double *nhit, double *vwall,
                               double &param, int &side)
{
  double yc[3];

  bool hit = line_tri_intersect(y0,y1,v0,v1,v2,norm,yc,param,side);

  // refine the hit fraction on the exact mapped path, and look for a
  //   curved-path re-entry the chord cannot see, as in 2d

  if (hit)
    refine_moving_param(start,stop,t0,tsub,v0,norm,xcm0,vcm,omega,
                        y0,y1,param);

  double hre;
  if (reentry && moving_reentry(start,stop,t0,tsub,v0,v1,v2,norm,
                                xcm0,vcm,omega,y0,y1,hre) &&
      (!hit || side != OUTSIDE || hre < param)) {
    hit = true;
    param = hre;
    side = OUTSIDE;
  }

  if (!hit) return false;

  // thit = time of collision measured from start of step
  // hit pt is along the particle's straight space-frame path

  double thit = t0 + param*tsub;
  point[0] = start[0] + param*(stop[0]-start[0]);
  point[1] = start[1] + param*(stop[1]-start[1]);
  point[2] = start[2] + param*(stop[2]-start[2]);

  // normal at time of hit
  // vwall = velocity of body surface at hit point = vcm + omega x r

  space_frame_vector(norm,thit,omega,nhit);

  double xcmt[3],delta[3];
  xcmt[0] = xcm0[0] + vcm[0]*thit;
  xcmt[1] = xcm0[1] + vcm[1]*thit;
  xcmt[2] = xcm0[2] + vcm[2]*thit;
  MathExtra::sub3(point,xcmt,delta);
  MathExtra::cross3(omega,delta,vwall);
  vwall[0] += vcm[0];
  vwall[1] += vcm[1];
  vwall[2] += vcm[2];

  return true;
}

/* ----------------------------------------------------------------------
   correct a particle collision with a moving rigid body for the finite
     mass of the body
   the collision model reflected the particle in the frame of the wall
     as though the body were infinitely massive; the body then receives
     the full impulse, so the recoil energy would be counted twice
   dim = 2 or 3, or 1 for axisymmetric
   mpre,mpost = super-particle mass before and after = fnum * weight *
     species mass; equal unless a surface reaction changed the species
   norm,vwall = outward surf normal and wall velocity at the hit point
     and time, as used by the mover for the rest of this step
   mpre,mpost = super-particle mass before and after the collision; they
     differ only when a surface reaction changed the species, in which
     case the impulse is mpost*v - mpre*vpre rather than mpost*(v - vpre)
   vpre = space-frame particle velocity before the collision
   v = space-frame particle velocity after the collision, corrected here
   point,thit = hit point and hit time measured from the start of step
   xcm0,vcm = body COM at start of step and its velocity
   invmass,invinertia = 1/M and 3x3 space-frame inverse inertia of body
   method: kmat = inverse-mass matrix of the body at the hit point
     = velocity change of the body surface at the hit point per unit
       impulse on the body = 1/M - [r x] Iinv [r x] for r = point - COM
     if the impulse is along the normal (specular, a frictionless wall)
       the exact elastic result is to scale it by 1/(1 + m n.K.n),
       which flips the normal relative velocity and conserves energy
     else (diffuse and other accommodating models) the particle leaves
       relative to the recoiled surface velocity, J = (1 + m K)^-1 Jinf
   in 2d only in-plane components are corrected, since the body
     cannot move out of plane
   in axisymmetric the body is a body of revolution about the x axis and
     may only translate along x and spin about x, so its response to an
     impulse is the azimuthal average of the general one.  in the local
     (x,r,theta) basis the mover works in, an impulse component
       along x     moves the body with 1/M, as in 2d/3d
       along r     moves it not at all: the radial direction at azimuth
                   phi is (cos phi, sin phi) in the space frame, which
                   averages to zero around the ring the particle
                   represents
       along theta likewise contributes no linear motion, but does spin
                   the body, with dv_theta = r^2/Ixx per unit impulse
     so kmat = diag(1/M, 0, r^2/Ixx), which is still symmetric positive
     semi-definite and so still conserves energy in the solve below.
     note this is not what the general formula gives for a body whose
     only inertia is Ixx: that would leave 1/M in the radial and
     azimuthal slots, which is exactly the part azimuthal averaging
     removes
   the body recoil takes effect on the next step, so for the rest of
     this step the mover moves the wall at its uncorrected velocity;
     if the corrected particle would then be overtaken by the wall
     (possible for an accommodating model when the sampled outgoing
     normal speed is smaller than the recoil, i.e. with probability
     of order (m/M)^2), the uncorrected reflection is kept instead
------------------------------------------------------------------------- */

void rigid_recoil(int dim, double mpre, double mpost,
                  double *norm, double *vwall,
                  double *vpre, double *v, double *point, double thit,
                  double *xcm0, double *vcm,
                  double invmass, double *invinertia)
{
  int i,j,k;
  double r[3],jinf[3],jnew[3],jt[3],kn[3],vmodel[3],wrel[3];
  double rx[3][3],t[3][3],kmat[3][3],a[3][3],ainv[3][3];

  // ncomp = # of velocity components the body can act on
  // 2d has no out-of-plane motion, axisymmetric does (the azimuthal
  //   component, which the body's spin acts on)

  int ncomp = (dim == 2) ? 2 : 3;

  // r = hit point relative to the body COM at the hit time
  // jinf = impulse the collision model gave the particle
  // axisymmetric: the COM is on the axis, so r[1] is the radius of the
  //   hit point and r[2] is zero; the components are (x,r,theta)

  for (k = 0; k < 3; k++) {
    vmodel[k] = v[k];
    r[k] = point[k] - (xcm0[k] + vcm[k]*thit);
    jinf[k] = mpost*v[k] - mpre*vpre[k];
  }
  if (dim == 2) r[2] = jinf[2] = 0.0;
  if (dim == 1) r[2] = 0.0;

  // kmat = 1/M - [r x] Iinv [r x], or its azimuthal average in axisym

  if (dim == 1) {
    for (i = 0; i < 3; i++)
      for (j = 0; j < 3; j++) kmat[i][j] = 0.0;
    kmat[0][0] = invmass;
    kmat[2][2] = r[1]*r[1]*invinertia[0];

  } else {
    rx[0][0] = 0.0;   rx[0][1] = -r[2]; rx[0][2] = r[1];
    rx[1][0] = r[2];  rx[1][1] = 0.0;   rx[1][2] = -r[0];
    rx[2][0] = -r[1]; rx[2][1] = r[0];  rx[2][2] = 0.0;

    for (i = 0; i < 3; i++)
      for (j = 0; j < 3; j++) {
        t[i][j] = 0.0;
        for (k = 0; k < 3; k++) t[i][j] += invinertia[3*i+k]*rx[k][j];
      }
    for (i = 0; i < 3; i++)
      for (j = 0; j < 3; j++) {
        kmat[i][j] = 0.0;
        for (k = 0; k < 3; k++) kmat[i][j] -= rx[i][k]*t[k][j];
      }
    for (i = 0; i < 3; i++) kmat[i][i] += invmass;
  }

  // impulse along the normal: scalar correction
  // else: solve (1 + m K) J = Jinf

  double jn = MathExtra::dot3(jinf,norm);
  for (k = 0; k < 3; k++) jt[k] = jinf[k] - jn*norm[k];

  if (mpre == mpost && MathExtra::lensq3(jt) <= EPSRECOIL*EPSRECOIL*jn*jn) {
    MathExtra::matvec(kmat,norm,kn);
    double scale = 1.0 / (1.0 + mpost*MathExtra::dot3(norm,kn));
    for (k = 0; k < 3; k++) jnew[k] = jinf[k] + (scale-1.0)*jn*norm[k];
  } else {
    for (i = 0; i < 3; i++)
      for (j = 0; j < 3; j++) a[i][j] = mpost*kmat[i][j];
    for (i = 0; i < 3; i++) a[i][i] += 1.0;
    MathExtra::invert3(a,ainv);
    MathExtra::matvec(ainv,jinf,jnew);
  }

  // jnew = mpost*v - mpre*vpre, so invert for v with the post-collision mass

  for (k = 0; k < ncomp; k++) v[k] = (jnew[k] + mpre*vpre[k]) / mpost;

  // keep the uncorrected reflection if the wall would overtake the particle
  // norm has no azimuthal component, so this test is the same in axisym

  MathExtra::sub3(v,vwall,wrel);
  if (MathExtra::dot3(wrel,norm) < 0.0)
    for (k = 0; k < ncomp; k++) v[k] = vmodel[k];
}

/* ----------------------------------------------------------------------
   detect intersection between a directed line segment and a triangle
   intersection is defined as any line segment pt (including end pts)
     in common with any triangle pt (interior, edge, vertex)
   one exception is if both line end pts are in plane of triangle,
     then is NOT an intersection
   start,stop = end points of directed line segment, can have zero length
   v0,v1,v2 = 3 vertices of triangle
   norm = unit vector normal to triangle plane
     pointing OUTSIDE via right-hand rule
   return TRUE if there is an intersection, else FALSE
   if TRUE also return:
     point = pt of intersection
     param = intersection pt is this fraction along line (0-1 inclusive)
     side = side of B that was hit = OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN
   use 0.0 instead of EPSSQNEG as above when checking if particles
     are inside surfaces
------------------------------------------------------------------------- */

bool line_tri_intersect_noeps(double *start, double *stop,
                              double *v0, double *v1, double *v2, double *norm,
                              double *point, double &param, int &side)
{
  double vec[3],start2stop[3],edge[3],pvec[3],xproduct[3];

  // if start,stop are on same side of triangle, no intersection
  // if start,stop are both in plane of triangle, no intersection

  MathExtra::sub3(start,v0,vec);
  double dotstart = MathExtra::dot3(norm,vec);
  MathExtra::sub3(stop,v0,vec);
  double dotstop = MathExtra::dot3(norm,vec);

  if (dotstart < 0.0 && dotstop < 0.0) return false;
  if (dotstart > 0.0 && dotstop > 0.0) return false;
  if (dotstart == 0.0 && dotstop == 0.0) return false;

  // param = parametric distance from start to stop
  //   at which tri plane is intersected
  // force param to be 0.0 to 1.0 inclusive

  MathExtra::sub3(v0,start,vec);
  MathExtra::sub3(stop,start,start2stop);
  param = MathExtra::dot3(norm,vec) / MathExtra::dot3(norm,start2stop);
  param = MAX(param,0.0);
  param = MIN(param,1.0);

  // point = intersection pt with plane of triangle

  point[0] = start[0] + param * start2stop[0];
  point[1] = start[1] + param * start2stop[1];
  point[2] = start[2] + param * start2stop[2];

  // test if intersection pt is inside triangle
  // edge = edge vector of triangle
  // pvec = vector from triangle vertex to intersection point
  // xproduct = cross product of edge with pvec
  // if dot product of xproduct with norm < 0.0 for any of 3 edges,
  //   intersection point is outside tri

  MathExtra::sub3(v1,v0,edge);
  MathExtra::sub3(point,v0,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) return false;

  MathExtra::sub3(v2,v1,edge);
  MathExtra::sub3(point,v1,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) return false;

  MathExtra::sub3(v0,v2,edge);
  MathExtra::sub3(point,v2,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) return false;

  // there is a valid intersection with triangle
  // set side to ONSUFR, OUTSIDE, or INSIDE
  // if start point is inside or outside then side = same
  // if particle started on triangle, side = ONSURF OUT/IN based on dotstop

  if (dotstart < 0.0) side = INSIDE;
  else if (dotstart > 0.0) side = OUTSIDE;
  else if (dotstop > 0.0) side = ONSURF2OUT;
  else side = ONSURF2IN;

  return true;
}

/* ----------------------------------------------------------------------
   determine which side of plane the point x,y,z is on
   plane is defined by vertex pt v and unit normal vec
   return -1,0,1 for below,on,above plane
------------------------------------------------------------------------- */

int whichside(double *v, double *norm, double x, double y, double z)
{
  double vec[3];
  vec[0] = x - v[0];
  vec[1] = y - v[1];
  vec[2] = z - v[2];

  double dotproduct = MathExtra::dot3(norm,vec);
  if (dotproduct < 0.0) return -1;
  else if (dotproduct > 0.0) return 1;
  else return 0;
}

/* ----------------------------------------------------------------------
   determine if point x lies on surface of hex defined by lo and hi
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

int point_on_hex(double *x, double *lo, double *hi)
{
  if ((x[0] == lo[0] || x[0] == hi[0]) &&
      x[1] >= lo[1] && x[1] <= hi[1] && x[2] >= lo[2] && x[2] <= hi[2])
    return 1;
  if ((x[1] == lo[1] || x[1] == hi[1]) &&
      x[0] >= lo[0] && x[0] <= hi[0] && x[2] >= lo[2] && x[2] <= hi[2])
    return 1;
  if ((x[2] == lo[2] || x[2] == hi[2]) &&
      x[0] >= lo[0] && x[0] <= hi[0] && x[1] >= lo[1] && x[1] <= hi[1])
    return 1;
  return 0;
}

/* ----------------------------------------------------------------------
   determine if point x lies inside or on surface of hex defined by lo and hi
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

int point_in_hex(double *x, double *lo, double *hi)
{
  if (x[0] >= lo[0] && x[0] <= hi[0] &&
      x[1] >= lo[1] && x[1] <= hi[1] &&
      x[2] >= lo[2] && x[2] <= hi[2]) return 1;
  return 0;
}


/* ----------------------------------------------------------------------
   determine if point x lies on edge or inside of tri defined by p1,p2,p3
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

int point_in_tri(double *x, double *p1, double *p2, double *p3, double *norm)
{
  // if not in plane of tri, then not inside tri

  if (whichside(p1,norm,x[0],x[1],x[2])) return 0;

  // enorm123 = 3 vecs normal to each edge of tri
  // are in plane of tri, pointing towards center of tri
  // enorms are NOT unit vectors

  double enorm1[3],enorm2[3],enorm3[3];

  double diff[3];
  MathExtra::sub3(p2,p1,diff);
  MathExtra::cross3(norm,diff,enorm1);
  MathExtra::sub3(p3,p2,diff);
  MathExtra::cross3(norm,diff,enorm2);
  MathExtra::sub3(p1,p3,diff);
  MathExtra::cross3(norm,diff,enorm3);

  // if (pt - vertex) dotted into tri edge normal < 0, then outside tri

  MathExtra::sub3(x,p1,diff);
  if (MathExtra::dot3(diff,enorm1) < 0.0) return 0;
  MathExtra::sub3(x,p2,diff);
  if (MathExtra::dot3(diff,enorm2) < 0.0) return 0;
  MathExtra::sub3(x,p3,diff);
  if (MathExtra::dot3(diff,enorm3) < 0.0) return 0;
  return 1;
}

/* ----------------------------------------------------------------------
   compute distance bewteen a point X and line segment (P1,P2)
   distance = nearest distance to any point on line segment
------------------------------------------------------------------------- */

double distsq_point_line(double *x, double *p1, double *p2)
{
  // A = vector from P1 to X
  // B = vector from P1 to P2

  double a[3],b[3],c[3];
  MathExtra::sub3(x,p1,a);
  MathExtra::sub3(p2,p1,b);

  // let P = projected point on infinite P1 to P2 line that is closest to X
  // alpha = fraction of distance from P1 to P2 that P is at
  // alpha can be < 0, or between 0 to 1, or > 1

  double alpha = MathExtra::dot3(a,b)/MathExtra::lensq3(b);

  // C = vector from point on P1P2 line to X
  // if alpha < 0.0, point on line is P1
  // if alpha > 1.0, point on line is P2
  // else point on line is P1 + alpha*(P2-P1)

  if (alpha >= 1.0) MathExtra::sub3(x,p2,c);
  else if (alpha > 0.0) {
    a[0] = p1[0] + alpha*b[0];
    a[1] = p1[1] + alpha*b[1];
    a[2] = p1[2] + alpha*b[2];
    MathExtra::sub3(x,a,c);
  } else MathExtra::sub3(x,p1,c);

  // return length of C

  return MathExtra::lensq3(c);
}

/* ----------------------------------------------------------------------
   compute distance bewteen a point X and triangle (P1,P2,P3) with NORM
   distance = nearest distance to any point within 2d triangle surface
------------------------------------------------------------------------- */

double distsq_point_tri(double *x, double *p1, double *p2, double *p3,
                        double *norm)
{
  double a[3],point[3],edge[3],pvec[3],xproduct[3];

  // A = vector from P1 to X

  MathExtra::sub3(x,p1,a);

  // point = projected point on infinite triangle plane
  // pdistsq = projected distance to plane

  double alpha = MathExtra::dot3(a,norm);
  point[0] = x[0] - alpha*norm[0];
  point[1] = x[1] - alpha*norm[1];
  point[2] = x[2] - alpha*norm[2];

  MathExtra::sub3(x,point,a);
  double pdistsq = MathExtra::lensq3(a);

  // test if projected point is inside triangle
  // edge = edge vector of triangle
  // pvec = vector from triangle vertex to projected point
  // xproduct = cross product of edge with pvec
  // if dot product of xproduct with norm < 0.0 for any of 3 edges,
  //   projected point is outside tri
  // if inside, return projected distance to plane

  int inside = 1;

  MathExtra::sub3(p2,p1,edge);
  MathExtra::sub3(point,p1,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtra::sub3(p3,p2,edge);
  MathExtra::sub3(point,p2,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtra::sub3(p1,p3,edge);
  MathExtra::sub3(point,p3,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  if (inside) return pdistsq;

  // projected point is outside triangle
  // compute minimum distance to any of 3 triangle edges
  // return sum of min distance and projected distance

  double rsq = distsq_point_line(point,p1,p2);
  rsq = MIN(rsq,distsq_point_line(point,p2,p3));
  rsq = MIN(rsq,distsq_point_line(point,p3,p1));
  return rsq + pdistsq;
}

/* ----------------------------------------------------------------------
   closest point CP on line segment (P1,P2) to point X
   return squared distance from X to CP, as distsq_point_line() does
------------------------------------------------------------------------- */

double closest_point_line(double *x, double *p1, double *p2, double *cp)
{
  double a[3],b[3],c[3];
  MathExtra::sub3(x,p1,a);
  MathExtra::sub3(p2,p1,b);

  double alpha = MathExtra::dot3(a,b)/MathExtra::lensq3(b);

  if (alpha >= 1.0) {
    cp[0] = p2[0]; cp[1] = p2[1]; cp[2] = p2[2];
  } else if (alpha > 0.0) {
    cp[0] = p1[0] + alpha*b[0];
    cp[1] = p1[1] + alpha*b[1];
    cp[2] = p1[2] + alpha*b[2];
  } else {
    cp[0] = p1[0]; cp[1] = p1[1]; cp[2] = p1[2];
  }

  MathExtra::sub3(x,cp,c);
  return MathExtra::lensq3(c);
}

/* ----------------------------------------------------------------------
   closest point CP on triangle (P1,P2,P3) with NORM to point X
   return squared distance from X to CP, as distsq_point_tri() does
------------------------------------------------------------------------- */

double closest_point_tri(double *x, double *p1, double *p2, double *p3,
                         double *norm, double *cp)
{
  double a[3],point[3],edge[3],pvec[3],xproduct[3],cpe[3];

  // point = X projected onto the triangle plane

  MathExtra::sub3(x,p1,a);
  double alpha = MathExtra::dot3(a,norm);
  point[0] = x[0] - alpha*norm[0];
  point[1] = x[1] - alpha*norm[1];
  point[2] = x[2] - alpha*norm[2];

  // inside the triangle: the projection is the closest point

  int inside = 1;

  MathExtra::sub3(p2,p1,edge);
  MathExtra::sub3(point,p1,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtra::sub3(p3,p2,edge);
  MathExtra::sub3(point,p2,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtra::sub3(p1,p3,edge);
  MathExtra::sub3(point,p3,pvec);
  MathExtra::cross3(edge,pvec,xproduct);
  if (MathExtra::dot3(xproduct,norm) < 0.0) inside = 0;

  if (inside) {
    cp[0] = point[0]; cp[1] = point[1]; cp[2] = point[2];
    return alpha*alpha;
  }

  // outside: the closest point is on the closest edge

  double rsq = closest_point_line(x,p1,p2,cp);
  double rsq2 = closest_point_line(x,p2,p3,cpe);
  if (rsq2 < rsq) {
    rsq = rsq2;
    cp[0] = cpe[0]; cp[1] = cpe[1]; cp[2] = cpe[2];
  }
  rsq2 = closest_point_line(x,p3,p1,cpe);
  if (rsq2 < rsq) {
    rsq = rsq2;
    cp[0] = cpe[0]; cp[1] = cpe[1]; cp[2] = cpe[2];
  }
  return rsq;
}

/* ----------------------------------------------------------------------
   compute distance bewteen a line segmeht XY and 2d quad lo/hi
------------------------------------------------------------------------- */

double dist_line_quad(double *x, double *y, double *lo, double *hi)
{
  double distsq;
  double pt[3],e1[3],e2[3];

  pt[2] = e1[2] = e2[2] = 0.0;

  // distance between 4 corner pts of quad and line segment

  pt[0] = lo[0]; pt[1] = lo[1];
  distsq = distsq_point_line(pt,x,y);
  pt[0] = hi[0]; pt[1] = lo[1];
  distsq = MIN(distsq,distsq_point_line(pt,x,y));
  pt[0] = lo[0]; pt[1] = hi[1];
  distsq = MIN(distsq,distsq_point_line(pt,x,y));
  pt[0] = hi[0]; pt[1] = hi[1];
  distsq = MIN(distsq,distsq_point_line(pt,x,y));

  // distance between line segment end pts and 4 quad edges

  e1[0] = lo[0]; e1[1] = lo[1]; e2[0] = lo[0]; e2[1] = hi[1];
  distsq = MIN(distsq,distsq_point_line(x,e1,e2));
  distsq = MIN(distsq,distsq_point_line(y,e1,e2));

  e1[0] = lo[0]; e1[1] = hi[1]; e2[0] = hi[0]; e2[1] = hi[1];
  distsq = MIN(distsq,distsq_point_line(x,e1,e2));
  distsq = MIN(distsq,distsq_point_line(y,e1,e2));

  e1[0] = hi[0]; e1[1] = hi[1]; e2[0] = hi[0]; e2[1] = lo[1];
  distsq = MIN(distsq,distsq_point_line(x,e1,e2));
  distsq = MIN(distsq,distsq_point_line(y,e1,e2));

  e1[0] = hi[0]; e1[1] = lo[1]; e2[0] = lo[0]; e2[1] = lo[1];
  distsq = MIN(distsq,distsq_point_line(x,e1,e2));
  distsq = MIN(distsq,distsq_point_line(y,e1,e2));

  return sqrt(distsq);
}

/* ----------------------------------------------------------------------
   compute distance bewteen a triangle XYZ with norm and 3d hex lo/hi
------------------------------------------------------------------------- */

double dist_tri_hex(double *x, double *y, double *z, double *norm,
                    double *lo, double *hi)
{
  double distsq;
  double pt[8][3],face[3];

  // convert lo/hi to 8 corner pts

  pt[0][0] = lo[0]; pt[0][1] = lo[1]; pt[0][2] = lo[2];
  pt[1][0] = hi[0]; pt[1][1] = lo[1]; pt[1][2] = lo[2];
  pt[2][0] = lo[0]; pt[2][1] = hi[1]; pt[2][2] = lo[2];
  pt[3][0] = hi[0]; pt[3][1] = hi[1]; pt[3][2] = lo[2];
  pt[4][0] = lo[0]; pt[4][1] = lo[1]; pt[4][2] = hi[2];
  pt[5][0] = hi[0]; pt[5][1] = lo[1]; pt[5][2] = hi[2];
  pt[6][0] = lo[0]; pt[6][1] = hi[1]; pt[6][2] = hi[2];
  pt[7][0] = hi[0]; pt[7][1] = hi[1]; pt[7][2] = hi[2];

  // distance between 8 corner pts of hex and tri

  distsq = distsq_point_tri(pt[0],x,y,z,norm);
  distsq = MIN(distsq,distsq_point_tri(pt[1],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[2],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[3],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[4],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[5],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[6],x,y,z,norm));
  distsq = MIN(distsq,distsq_point_tri(pt[7],x,y,z,norm));

  // distance between tri corner pts and 6 hex faces (2 tris per face)

  face[0] = -1.0; face[1] = 0.0; face[2] = 0.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[4],pt[6],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[4],pt[6],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[4],pt[6],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[6],pt[2],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[6],pt[2],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[6],pt[2],face));

  face[0] = 1.0; face[1] = 0.0; face[2] = 0.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[1],pt[3],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[1],pt[3],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[1],pt[3],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[1],pt[7],pt[5],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[1],pt[7],pt[5],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[1],pt[7],pt[5],face));

  face[0] = 0.0; face[1] = -1.0; face[2] = 0.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[1],pt[5],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[1],pt[5],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[1],pt[5],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[5],pt[4],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[5],pt[4],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[5],pt[4],face));

  face[0] = 0.0; face[1] = 1.0; face[2] = 0.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[2],pt[6],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[2],pt[6],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[2],pt[6],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[2],pt[7],pt[3],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[2],pt[7],pt[3],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[2],pt[7],pt[3],face));

  face[0] = 0.0; face[1] = 0.0; face[2] = -1.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[2],pt[3],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[2],pt[3],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[2],pt[3],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[0],pt[3],pt[1],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[0],pt[3],pt[1],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[0],pt[3],pt[1],face));

  face[0] = 0.0; face[1] = 0.0; face[2] = 1.0;
  distsq = MIN(distsq,distsq_point_tri(x,pt[4],pt[5],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[4],pt[5],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[4],pt[5],pt[7],face));
  distsq = MIN(distsq,distsq_point_tri(x,pt[4],pt[7],pt[6],face));
  distsq = MIN(distsq,distsq_point_tri(y,pt[4],pt[7],pt[6],face));
  distsq = MIN(distsq,distsq_point_tri(z,pt[4],pt[7],pt[6],face));

  return sqrt(distsq);
}

/* ----------------------------------------------------------------------
   return minimum fractional distance that X is from line pts V0 or V1
   lensq = length of line
   frac = (length of X-V0 or X-V1) / lensq
   return fracsq = square of frac
------------------------------------------------------------------------- */

double line_fraction(double *x, double *v0, double *v1)
{
  double segment[3];

  MathExtra::sub3(v0,v1,segment);
  double lensq = MathExtra::lensq3(segment);

  MathExtra::sub3(x,v0,segment);
  double fracsq = MathExtra::lensq3(segment)/lensq;
  MathExtra::sub3(x,v1,segment);
  fracsq = MIN(fracsq,MathExtra::lensq3(segment)/lensq);

  return fracsq;
}

/* ----------------------------------------------------------------------
   return minimum fractional distance that X is from triangle pts V0, V1, V2
   lensq = min length of any of 3 triangle edges
   frac = (length of X-V0 or X-V1 or X-V2) / lensq
   return fracsq = square of frac
------------------------------------------------------------------------- */

double tri_fraction(double *x, double *v0, double *v1, double *v2)
{
  double segment[3];

  MathExtra::sub3(v0,v1,segment);
  double lensq = MathExtra::lensq3(segment);
  MathExtra::sub3(v1,v2,segment);
  lensq = MIN(lensq,MathExtra::lensq3(segment));
  MathExtra::sub3(v0,v2,segment);
  lensq = MIN(lensq,MathExtra::lensq3(segment));

  MathExtra::sub3(x,v0,segment);
  double fracsq = MathExtra::lensq3(segment)/lensq;
  MathExtra::sub3(x,v1,segment);
  fracsq = MIN(fracsq,MathExtra::lensq3(segment)/lensq);
  MathExtra::sub3(x,v2,segment);
  fracsq = MIN(fracsq,MathExtra::lensq3(segment)/lensq);

  return fracsq;
}

/* ----------------------------------------------------------------------
   compute area of an arbitrary convex polygon (does not work for concave)
   npoint = number of points
   cpath = series of x,y,z triplets that define the polygon
            e.g. returned from cut2/3d clip_external() function
   center = computed centroid of polygon
------------------------------------------------------------------------- */

double poly_area(int npoint, double *cpath, double* center)
{
  double area = 0.0;
  double v1[3],v2[3],xproduct[3];
  double pt0[3],pti[3],ptip1[3],tri_center[3];

  center[0] = 0.0;
  center[1] = 0.0;
  center[2] = 0.0;

  pt0[0] = cpath[0];
  pt0[1] = cpath[1];
  pt0[2] = cpath[2];

  for (int i = 1; i < npoint-1; i++) {
    pti[0] = cpath[3*i];
    pti[1] = cpath[3*i+1];
    pti[2] = cpath[3*i+2];

    ptip1[0] = cpath[3*(i+1)];
    ptip1[1] = cpath[3*(i+1)+1];
    ptip1[2] = cpath[3*(i+1)+2];

    MathExtra::sub3(pti,pt0,v1);
    MathExtra::sub3(ptip1,pt0,v2);
    MathExtra::cross3(v1,v2,xproduct);
    double tri_area = 0.5*sqrt(MathExtra::dot3(xproduct,xproduct));

    MathExtra::add3(pt0,pti,tri_center);
    MathExtra::add3(tri_center,ptip1,tri_center);
    MathExtra::scale3(tri_area/3.0,tri_center);
    MathExtra::add3(center,tri_center,center);
    area += tri_area;
  }

  // degenerate (zero-area) polygon: use 1st point as center to avoid NaN

  if (area > 0.0) MathExtra::scale3(1.0/area,center);
  else {
    center[0] = pt0[0];
    center[1] = pt0[1];
    center[2] = pt0[2];
  }

  return area;
}

/* ---------------------------------------------------------------------- */

}
