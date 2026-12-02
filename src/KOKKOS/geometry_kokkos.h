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

#ifndef SPARTA_GEOMETRY_KOKKOS_H
#define SPARTA_GEOMETRY_KOKKOS_H

#include "math_extra_kokkos.h"

#define EPSSQ 1.0e-16
#define EPSSQNEG -1.0e-16
#define EPSSELF 1.0e-6
#define EPSTIME 1.0e-16
#define NOFACE -1           // same as Geometry
#define EPSRECOIL 1.0e-8    // same as Geometry
#define EPSREFINE 1.0e-15   // same as Geometry
#define MAXREFINE 10        // same as Geometry
#define MAXREENTRY 60       // same as Geometry

enum{OUTSIDE,INSIDE,ONSURF2OUT,ONSURF2IN};    // same as Update

namespace GeometryKokkos {

/* ----------------------------------------------------------------------
   determine which side of plane the point x,y,z is on
   plane is defined by vertex pt v and unit normal vec
   return -1,0,1 for below,on,above plane
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int whichside(double *v, double *norm, double x, double y, double z)
{
  double vec[3];
  vec[0] = x - v[0];
  vec[1] = y - v[1];
  vec[2] = z - v[2];

  double dotproduct = MathExtraKokkos::dot3(norm,vec);
  if (dotproduct < 0.0) return -1;
  else if (dotproduct > 0.0) return 1;
  else return 0;
};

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

KOKKOS_INLINE_FUNCTION
bool line_line_intersect(double *start, double *stop,
                         double *v0, double *v1, double *norm,
                         double *point, double &param, int &side, int id=0)
{
  (void)id;
  double vec[3],start2stop[3],edge[3],pvec[3];

  // if start,stop are on same side of line B, no intersection
  // if start,stop are both on infinite line B, no intersection

  MathExtraKokkos::sub3(start,v0,vec);
  double dotstart = MathExtraKokkos::dot3(norm,vec);
  MathExtraKokkos::sub3(stop,v0,vec);
  double dotstop = MathExtraKokkos::dot3(norm,vec);

  if (dotstart < 0.0 && dotstop < 0.0) return false;
  if (dotstart > 0.0 && dotstop > 0.0) return false;
  if (dotstart == 0.0 && dotstop == 0.0) return false;

  // param = parametric distance from start to stop
  //   at which line B is intersected
  // param = must be 0.0 to 1.0 inclusive, else no intersection

  MathExtraKokkos::sub3(v0,start,vec);
  MathExtraKokkos::sub3(stop,start,start2stop);
  param = MathExtraKokkos::dot3(norm,vec) / MathExtraKokkos::dot3(norm,start2stop);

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

  MathExtraKokkos::sub3(v1,v0,edge);
  MathExtraKokkos::sub3(point,v0,pvec);
  if (MathExtraKokkos::dot3(edge,pvec) < EPSSQNEG) return false;
  MathExtraKokkos::sub3(point,v1,pvec);
  if (MathExtraKokkos::dot3(edge,pvec) > EPSSQ) return false;

  // there is a valid intersection with line B
  // set side to ONSUFR, OUTSIDE, or INSIDE
  // if start point is inside or outside then side = same
  // if particle started on line B, side = ONSURF OUT/IN based on dotstop

  if (dotstart < 0.0) side = INSIDE;
  else if (dotstart > 0.0) side = OUTSIDE;
  else if (dotstop > 0.0) side = ONSURF2OUT;
  else side = ONSURF2IN;

  return true;
};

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
   return 1 if crosses with 0.0 <= t <= tdelta
   if crosses, also return nc, t1, t2 (can be two collisions)
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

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

KOKKOS_INLINE_FUNCTION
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
  MathExtraKokkos::sub3(v2,v1,vec);
  double lenbig = MathExtraKokkos::len3(vec);
  MathExtraKokkos::sub3(xc,v1,vec);
  double lensmall = MathExtraKokkos::len3(vec);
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

  double dot = MathExtraKokkos::dot3(norm,vc);
  if (dot < 0.0) side = OUTSIDE;
  else side = INSIDE;

  param = t1/tdelta;
  return true;
};

/* ----------------------------------------------------------------------
   check for an axisymmetric move crossing a moving rigid-body line seg
   same args and semantics as Geometry::axi_line_moving_intersect():
     the body frame is a Galilean boost along the symmetry axis, so the
     static axisymmetric test applies unchanged in it
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
bool axi_line_moving_intersect(double tdelta, double *x, double *v,
                               double dtbody, double *v1, double *v2,
                               double *norm, int selfflag,
                               const double *vcm, const double *omega,
                               double *xc, double *vc, double *nhit,
                               double *vwallhit, double &param, int &side)
{
  double xb[3],vb[3];

  xb[0] = x[0] - vcm[0]*dtbody;
  xb[1] = x[1];
  xb[2] = x[2];
  vb[0] = v[0] - vcm[0];
  vb[1] = v[1];
  vb[2] = v[2];

  double lo[3],hi[3];
  lo[0] = lo[1] = lo[2] = 0.0;
  hi[0] = hi[1] = hi[2] = 0.0;

  if (!axi_line_intersect(tdelta,xb,vb,NOFACE,lo,hi,v1,v2,norm,selfflag,
                          xc,vc,param,side)) return false;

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

KOKKOS_INLINE_FUNCTION
bool line_tri_intersect(double *start, double *stop,
                        double *v0, double *v1, double *v2, double *norm,
                        double *point, double &param, int &side)
{
  double vec[3],start2stop[3],edge[3],pvec[3],xproduct[3];

  // if start,stop are on same side of triangle, no intersection
  // if start,stop are both in plane of triangle, no intersection

  MathExtraKokkos::sub3(start,v0,vec);
  double dotstart = MathExtraKokkos::dot3(norm,vec);
  MathExtraKokkos::sub3(stop,v0,vec);
  double dotstop = MathExtraKokkos::dot3(norm,vec);

  if (dotstart < 0.0 && dotstop < 0.0) return false;
  if (dotstart > 0.0 && dotstop > 0.0) return false;
  if (dotstart == 0.0 && dotstop == 0.0) return false;

  // param = parametric distance from start to stop
  //   at which tri plane is intersected
  // force param to be 0.0 to 1.0 inclusive

  MathExtraKokkos::sub3(v0,start,vec);
  MathExtraKokkos::sub3(stop,start,start2stop);
  param = MathExtraKokkos::dot3(norm,vec) / MathExtraKokkos::dot3(norm,start2stop);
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

  MathExtraKokkos::sub3(v1,v0,edge);
  MathExtraKokkos::sub3(point,v0,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < EPSSQNEG) return false;

  MathExtraKokkos::sub3(v2,v1,edge);
  MathExtraKokkos::sub3(point,v1,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < EPSSQNEG) return false;

  MathExtraKokkos::sub3(v0,v2,edge);
  MathExtraKokkos::sub3(point,v2,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < EPSSQNEG) return false;

  // there is a valid intersection with triangle
  // set side to ONSUFR, OUTSIDE, or INSIDE
  // if start point is inside or outside then side = same
  // if particle started on triangle, side = ONSURF OUT/IN based on dotstop

  if (dotstart < 0.0) side = INSIDE;
  else if (dotstart > 0.0) side = OUTSIDE;
  else if (dotstop > 0.0) side = ONSURF2OUT;
  else side = ONSURF2IN;

  return true;
};

/* ----------------------------------------------------------------------
   compute whether line intersects an orthogonal 2d quad cell
   intersection is defined as
     any line pt (interior, vertex) in common with
     any quad pt (interior, edge, vertex)
   v0,v1 and norm = 2 vertices of line and unit normal vec
   lo,hi = opposite corner pts of quad
   return 1 if intersection, else 0
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   compute any intersection of edges of orthogonal 2d quad cell with a line
   line interior to quad cell has no intersection
   v0,v1 and norm = 2 vertices of line and unit normal vec
   lo,hi = opposite corner pts of quad
   return 1 if intersection, else 0
   return xc = intersection point if there is one
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   compute whether line touches iface of orthogonal 2d quad cell
   touch is defined as
     line end pt = any face pt (edge, vertex)
   v0,v1 = 2 vertices of line
   iface = 0 to 3 = XLO,XHI,YLO,YHI
   lo,hi = opposite corner pts of quad
   return 1 if touches, else 0
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int line_quad_face_touch(double *v0, double *v1, int iface,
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
};

/* ----------------------------------------------------------------------
   compute whether triangle intersects an orthogonal 3d hex cell
   intersection is defined as
     any triangle pt (interior, edge, vertex) in common with
     any hex pt (interior, face, edge, vertex)
   v0,v1,v2 and norm = 3 vertices of triangle and unit normal vec
   lo,hi = opposite corner pts of hex
   return 1 if intersection, else 0
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   compute any intersection of edges/faces of orthogonal 3d hex cell with a tri
   tri interior to quad cell has no intersection
   v0,v1,v2 and norm = 3 vertices of triangle and unit normal vec
   lo,hi = opposite corner pts of hex
   return 1 if intersection, else 0
   return xc = intersection point if there is one
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   compute whether triangle touches iface of orthogonal 3d hex cell
   touch is defined as
     triangle corner pt = any face pt (interior, edge, vertex)
   v0,v1,v2 = 3 vertices of triangle
   iface = 0 to 5 = XLO,XHI,YLO,YHI,ZLO,ZHI
   lo,hi = opposite corner pts of quad
   return 1 if touches, else 0
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int tri_hex_face_touch(double *v0, double *v1, double *v2, int iface,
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
};

/* ----------------------------------------------------------------------
   determine if point x lies on surface of hex defined by lo and hi
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   determine if point x lies inside or on surface of hex defined by lo and hi
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int point_in_hex(double *x, double *lo, double *hi)
{
  if (x[0] >= lo[0] && x[0] <= hi[0] &&
      x[1] >= lo[1] && x[1] <= hi[1] &&
      x[2] >= lo[2] && x[2] <= hi[2]) return 1;
  return 0;
};

/* ----------------------------------------------------------------------
   determine if point x lies on edge or inside of tri defined by p1,p2,p3
   return 1 if it does, 0 if not
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
int point_in_tri(double *x, double *p1, double *p2, double *p3, double *norm)
{
  // if not in plane of tri, then not inside tri

  if (whichside(p1,norm,x[0],x[1],x[2])) return 0;

  // enorm123 = 3 vecs normal to each edge of tri
  // are in plane of tri, pointing towards center of tri
  // enorms are NOT unit vectors

  double enorm1[3],enorm2[3],enorm3[3];

  double diff[3];
  MathExtraKokkos::sub3(p2,p1,diff);
  MathExtraKokkos::cross3(norm,diff,enorm1);
  MathExtraKokkos::sub3(p3,p2,diff);
  MathExtraKokkos::cross3(norm,diff,enorm2);
  MathExtraKokkos::sub3(p1,p3,diff);
  MathExtraKokkos::cross3(norm,diff,enorm3);

  // if (pt - vertex) dotted into tri edge normal < 0, then outside tri

  MathExtraKokkos::sub3(x,p1,diff);
  if (MathExtraKokkos::dot3(diff,enorm1) < 0.0) return 0;
  MathExtraKokkos::sub3(x,p2,diff);
  if (MathExtraKokkos::dot3(diff,enorm2) < 0.0) return 0;
  MathExtraKokkos::sub3(x,p3,diff);
  if (MathExtraKokkos::dot3(diff,enorm3) < 0.0) return 0;
  return 1;
};

/* ----------------------------------------------------------------------
   compute distance bewteen a point X and line segment (P1,P2)
   distance = nearest distance to any point on line segment
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double distsq_point_line(double *x, double *p1, double *p2)
{
  // A = vector from P1 to X
  // B = vector from P1 to P2

  double a[3],b[3],c[3];
  MathExtraKokkos::sub3(x,p1,a);
  MathExtraKokkos::sub3(p2,p1,b);

  // let P = projected point on infinite P1 to P2 line that is closest to X
  // alpha = fraction of distance from P1 to P2 that P is at
  // alpha can be < 0, or between 0 to 1, or > 1

  double alpha = MathExtraKokkos::dot3(a,b)/MathExtraKokkos::lensq3(b);

  // C = vector from point on P1P2 line to X
  // if alpha < 0.0, point on line is P1
  // if alpha > 1.0, point on line is P2
  // else point on line is P1 + alpha*(P2-P1)

  if (alpha >= 1.0) MathExtraKokkos::sub3(x,p2,c);
  else if (alpha > 0.0) {
    a[0] = p1[0] + alpha*b[0];
    a[1] = p1[1] + alpha*b[1];
    a[2] = p1[2] + alpha*b[2];
    MathExtraKokkos::sub3(x,a,c);
  } else MathExtraKokkos::sub3(x,p1,c);

  // return length of C

  return MathExtraKokkos::lensq3(c);
};

/* ----------------------------------------------------------------------
   compute distance bewteen a point X and triangle (P1,P2,P3) with NORM
   distance = nearest distance to any point within 2d triangle surface
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double distsq_point_tri(double *x, double *p1, double *p2, double *p3,
                        double *norm)
{
  double a[3],point[3],edge[3],pvec[3],xproduct[3];

  // A = vector from P1 to X

  MathExtraKokkos::sub3(x,p1,a);

  // point = projected point on infinite triangle plane
  // pdistsq = projected distance to plane

  double alpha = MathExtraKokkos::dot3(a,norm);
  point[0] = x[0] - alpha*norm[0];
  point[1] = x[1] - alpha*norm[1];
  point[2] = x[2] - alpha*norm[2];

  MathExtraKokkos::sub3(x,point,a);
  double pdistsq = MathExtraKokkos::lensq3(a);

  // test if projected point is inside triangle
  // edge = edge vector of triangle
  // pvec = vector from triangle vertex to projected point
  // xproduct = cross product of edge with pvec
  // if dot product of xproduct with norm < 0.0 for any of 3 edges,
  //   projected point is outside tri
  // if inside, return projected distance to plane

  int inside = 1;

  MathExtraKokkos::sub3(p2,p1,edge);
  MathExtraKokkos::sub3(point,p1,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtraKokkos::sub3(p3,p2,edge);
  MathExtraKokkos::sub3(point,p2,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < 0.0) inside = 0;

  MathExtraKokkos::sub3(p1,p3,edge);
  MathExtraKokkos::sub3(point,p3,pvec);
  MathExtraKokkos::cross3(edge,pvec,xproduct);
  if (MathExtraKokkos::dot3(xproduct,norm) < 0.0) inside = 0;

  if (inside) return pdistsq;

  // projected point is outside triangle
  // compute minimum distance to any of 3 triangle edges
  // return sum of min distance and projected distance

  double rsq = distsq_point_line(point,p1,p2);
  rsq = MIN(rsq,distsq_point_line(point,p2,p3));
  rsq = MIN(rsq,distsq_point_line(point,p3,p1));
  return rsq + pdistsq;
};

/* ----------------------------------------------------------------------
   compute distance bewteen a line segmeht XY and 2d quad lo/hi
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   compute distance bewteen a triangle XYZ with norm and 3d hex lo/hi
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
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
};

/* ----------------------------------------------------------------------
   return minimum fractional distance that X is from line pts V0 or V1
   lensq = length of line
   frac = (length of X-V0 or X-V1) / lensq
   return fracsq = square of frac
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double line_fraction(double *x, double *v0, double *v1)
{
  double segment[3];

  MathExtraKokkos::sub3(v0,v1,segment);
  double lensq = MathExtraKokkos::lensq3(segment);

  MathExtraKokkos::sub3(x,v0,segment);
  double fracsq = MathExtraKokkos::lensq3(segment)/lensq;
  MathExtraKokkos::sub3(x,v1,segment);
  fracsq = MIN(fracsq,MathExtraKokkos::lensq3(segment)/lensq);

  return fracsq;
};

/* ----------------------------------------------------------------------
   return minimum fractional distance that X is from triangle pts V0, V1, V2
   lensq = min length of any of 3 triangle edges
   frac = (length of X-V0 or X-V1 or X-V2) / lensq
   return fracsq = square of frac
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
double tri_fraction(double *x, double *v0, double *v1, double *v2)
{
  double segment[3];

  MathExtraKokkos::sub3(v0,v1,segment);
  double lensq = MathExtraKokkos::lensq3(segment);
  MathExtraKokkos::sub3(v1,v2,segment);
  lensq = MIN(lensq,MathExtraKokkos::lensq3(segment));
  MathExtraKokkos::sub3(v0,v2,segment);
  lensq = MIN(lensq,MathExtraKokkos::lensq3(segment));

  MathExtraKokkos::sub3(x,v0,segment);
  double fracsq = MathExtraKokkos::lensq3(segment)/lensq;
  MathExtraKokkos::sub3(x,v1,segment);
  fracsq = MIN(fracsq,MathExtraKokkos::lensq3(segment)/lensq);
  MathExtraKokkos::sub3(x,v2,segment);
  fracsq = MIN(fracsq,MathExtraKokkos::lensq3(segment)/lensq);

  return fracsq;
};

/* ---------------------------------------------------------------------- */


/* ----------------------------------------------------------------------
   helpers for intersection of a particle path with a moving rigid body
   device versions of the Geometry:: functions of the same names,
     see geometry.cpp for the derivation
   the body translates at constant vcm and rotates at constant omega
     about its center-of-mass over the course of one timestep
   time T is measured from the start of the step, when the body's
     line/tri elements are at their stored positions
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void body_frame_point(const double *pt, double t,
                      const double *xcm0, const double *vcm,
                      const double *omega, double *y)
{
  double xcmt[3],delta[3],axis[3],q[4],dnew[3];
  double rot[3][3];

  xcmt[0] = xcm0[0] + vcm[0]*t;
  xcmt[1] = xcm0[1] + vcm[1]*t;
  xcmt[2] = xcm0[2] + vcm[2]*t;
  MathExtraKokkos::sub3(pt,xcmt,delta);

  double wmag = MathExtraKokkos::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtraKokkos::axisangle_to_quat(axis,-angle,q);
    MathExtraKokkos::quat_to_mat(q,rot);
    MathExtraKokkos::matvec(rot,delta,dnew);
    MathExtraKokkos::add3(xcm0,dnew,y);
  } else {
    y[0] = pt[0] - vcm[0]*t;
    y[1] = pt[1] - vcm[1]*t;
    y[2] = pt[2] - vcm[2]*t;
  }
}

KOKKOS_INLINE_FUNCTION
void space_frame_vector(const double *vec, double t, const double *omega,
                        double *result)
{
  double axis[3],q[4];
  double rot[3][3];

  double wmag = MathExtraKokkos::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtraKokkos::axisangle_to_quat(axis,angle,q);
    MathExtraKokkos::quat_to_mat(q,rot);
    MathExtraKokkos::matvec(rot,vec,result);
  } else {
    result[0] = vec[0];
    result[1] = vec[1];
    result[2] = vec[2];
  }
}

/* ----------------------------------------------------------------------
   map the two endpoints of one particle path into the frame where the
     body is frozen at its start-of-step configuration
   same as Geometry::body_frame_path(): done once per path per body by
     the caller, not once per element
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void body_frame_path(const double *start, const double *stop,
                     double t0, double tsub,
                     const double *xcm0, const double *vcm,
                     const double *omega, double *y0, double *y1)
{
  body_frame_point(start,t0,xcm0,vcm,omega,y0);
  body_frame_point(stop,t0+tsub,xcm0,vcm,omega,y1);
}

KOKKOS_INLINE_FUNCTION
void body_frame_state(const double *pt, const double *u, double t,
                      const double *xcm0, const double *vcm,
                      const double *omega, double *y, double *dy)
{
  double xcmt[3],delta[3],rel[3],wxd[3],axis[3],q[4],dnew[3];
  double rot[3][3];

  xcmt[0] = xcm0[0] + vcm[0]*t;
  xcmt[1] = xcm0[1] + vcm[1]*t;
  xcmt[2] = xcm0[2] + vcm[2]*t;
  MathExtraKokkos::sub3(pt,xcmt,delta);

  MathExtraKokkos::cross3(omega,delta,wxd);
  MathExtraKokkos::sub3(u,wxd,rel);

  double wmag = MathExtraKokkos::len3(omega);
  double angle = wmag*t;

  if (angle != 0.0) {
    axis[0] = omega[0]/wmag;
    axis[1] = omega[1]/wmag;
    axis[2] = omega[2]/wmag;
    MathExtraKokkos::axisangle_to_quat(axis,-angle,q);
    MathExtraKokkos::quat_to_mat(q,rot);
    MathExtraKokkos::matvec(rot,delta,dnew);
    MathExtraKokkos::add3(xcm0,dnew,y);
    MathExtraKokkos::matvec(rot,rel,dy);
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
   refine the hit fraction of a collision with a moving body element on
     the exact mapped particle path
   same method and semantics as Geometry::refine_moving_param(), where
     the error it removes is derived
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void refine_moving_param(const double *start, const double *stop,
                         double t0, double tsub,
                         const double *v0, const double *norm,
                         const double *xcm0, const double *vcm,
                         const double *omega,
                         const double *y0, const double *y1, double &param)
{
  double x[3],y[3],dy[3],u[3],delta[3];

  if (omega[0] == 0.0 && omega[1] == 0.0 && omega[2] == 0.0) return;
  if (tsub == 0.0) return;
  if (param <= 0.0 || param >= 1.0) return;

  MathExtraKokkos::sub3(y0,v0,delta);
  double f0 = MathExtraKokkos::dot3(delta,norm);
  MathExtraKokkos::sub3(y1,v0,delta);
  double f1 = MathExtraKokkos::dot3(delta,norm);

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
    MathExtraKokkos::sub3(y,v0,delta);
    double f = MathExtraKokkos::dot3(delta,norm);
    if (f == 0.0) break;

    if ((f > 0.0) == (f0 > 0.0)) lo = h;
    else hi = h;

    double df = tsub*MathExtraKokkos::dot3(dy,norm);
    if (df == 0.0) {
      h = 0.5*(lo+hi);
      continue;
    }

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
     cannot see, for a path which starts on the body's surface and
     curves back into it
   same method and semantics as Geometry::moving_reentry(), where the
     mechanism is derived; v2 = nullptr for a 2d line segment
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
bool moving_reentry(const double *start, const double *stop,
                    double t0, double tsub,
                    const double *v0, const double *v1, const double *v2,
                    const double *norm,
                    const double *xcm0, const double *vcm,
                    const double *omega,
                    const double *y0, const double *y1, double &h)
{
  double x[3],y[3],dy[3],u[3],delta[3];

  if (omega[0] == 0.0 && omega[1] == 0.0 && omega[2] == 0.0) return false;
  if (tsub == 0.0) return false;

  MathExtraKokkos::sub3(y1,v0,delta);
  double f1 = MathExtraKokkos::dot3(delta,norm);
  if (f1 >= 0.0) return false;
  MathExtraKokkos::sub3(y0,v0,delta);
  double f0 = MathExtraKokkos::dot3(delta,norm);

  u[0] = (stop[0]-start[0])/tsub - vcm[0];
  u[1] = (stop[1]-start[1])/tsub - vcm[1];
  u[2] = (stop[2]-start[2])/tsub - vcm[2];

  body_frame_state(start,u,t0,xcm0,vcm,omega,y,dy);
  double g0 = tsub*MathExtraKokkos::dot3(dy,norm);
  body_frame_state(stop,u,t0+tsub,xcm0,vcm,omega,y,dy);
  double g1 = tsub*MathExtraKokkos::dot3(dy,norm);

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

  x[0] = start[0] + hm*(stop[0]-start[0]);
  x[1] = start[1] + hm*(stop[1]-start[1]);
  x[2] = start[2] + hm*(stop[2]-start[2]);
  body_frame_state(x,u,t0+hm*tsub,xcm0,vcm,omega,y,dy);
  MathExtraKokkos::sub3(y,v0,delta);
  double fm = MathExtraKokkos::dot3(delta,norm);
  if (fm <= 0.0) return false;

  double lo = hm;
  double hi = 1.0;
  double hh = hm + (1.0-hm)*fm/(fm-f1);

  for (int iter = 0; iter < MAXREENTRY; iter++) {
    x[0] = start[0] + hh*(stop[0]-start[0]);
    x[1] = start[1] + hh*(stop[1]-start[1]);
    x[2] = start[2] + hh*(stop[2]-start[2]);
    body_frame_state(x,u,t0+hh*tsub,xcm0,vcm,omega,y,dy);
    MathExtraKokkos::sub3(y,v0,delta);
    double f = MathExtraKokkos::dot3(delta,norm);
    if (f == 0.0) break;
    if (f > 0.0) lo = hh;
    else hi = hh;

    double df = tsub*MathExtraKokkos::dot3(dy,norm);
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

  x[0] = start[0] + hh*(stop[0]-start[0]);
  x[1] = start[1] + hh*(stop[1]-start[1]);
  x[2] = start[2] + hh*(stop[2]-start[2]);
  body_frame_point(x,t0+hh*tsub,xcm0,vcm,omega,y);

  if (v2 == nullptr) {
    double e[3];
    MathExtraKokkos::sub3(v1,v0,e);
    MathExtraKokkos::sub3(y,v0,delta);
    double len2 = e[0]*e[0] + e[1]*e[1];
    double s = (delta[0]*e[0] + delta[1]*e[1]) / len2;
    if (s < 0.0 || s > 1.0) return false;
  } else {
    double e[3],c[3];
    const double *a[3] = {v0,v1,v2};
    for (int k = 0; k < 3; k++) {
      const double *p = a[k];
      const double *q = a[(k+1)%3];
      MathExtraKokkos::sub3(q,p,e);
      MathExtraKokkos::sub3(y,p,delta);
      MathExtraKokkos::cross3(e,delta,c);
      if (MathExtraKokkos::dot3(c,norm) < 0.0) return false;
    }
  }

  h = hh;
  return true;
}

/* ----------------------------------------------------------------------
   detect intersection between the path of a moving particle and
     a line segment which is part of a moving rigid body
   same args and semantics as Geometry::line_line_moving_intersect()
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
bool line_line_moving_intersect(double *start, double *stop,
                                double t0, double tsub,
                                double *v0, double *v1, double *norm,
                                const double *xcm0, const double *vcm,
                                const double *omega,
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
  //   can re-enter where the chord sees no crossing

  double hre;
  if (reentry && moving_reentry(start,stop,t0,tsub,v0,v1,nullptr,norm,
                                xcm0,vcm,omega,y0,y1,hre) &&
      (!hit || side != OUTSIDE || hre < param)) {
    hit = true;
    param = hre;
    side = OUTSIDE;
  }

  if (!hit) return false;

  double thit = t0 + param*tsub;
  point[0] = start[0] + param*(stop[0]-start[0]);
  point[1] = start[1] + param*(stop[1]-start[1]);
  point[2] = 0.0;

  space_frame_vector(norm,thit,omega,nhit);

  double xcmt[3],delta[3];
  xcmt[0] = xcm0[0] + vcm[0]*thit;
  xcmt[1] = xcm0[1] + vcm[1]*thit;
  xcmt[2] = xcm0[2] + vcm[2]*thit;
  MathExtraKokkos::sub3(point,xcmt,delta);
  MathExtraKokkos::cross3(omega,delta,vwall);
  vwall[0] += vcm[0];
  vwall[1] += vcm[1];
  vwall[2] += vcm[2];

  return true;
}

/* ----------------------------------------------------------------------
   detect intersection between the path of a moving particle and
     a triangle which is part of a moving rigid body
   same args and semantics as Geometry::line_tri_moving_intersect()
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
bool line_tri_moving_intersect(double *start, double *stop,
                               double t0, double tsub,
                               double *v0, double *v1, double *v2,
                               double *norm,
                               const double *xcm0, const double *vcm,
                               const double *omega,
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

  double thit = t0 + param*tsub;
  point[0] = start[0] + param*(stop[0]-start[0]);
  point[1] = start[1] + param*(stop[1]-start[1]);
  point[2] = start[2] + param*(stop[2]-start[2]);

  space_frame_vector(norm,thit,omega,nhit);

  double xcmt[3],delta[3];
  xcmt[0] = xcm0[0] + vcm[0]*thit;
  xcmt[1] = xcm0[1] + vcm[1]*thit;
  xcmt[2] = xcm0[2] + vcm[2]*thit;
  MathExtraKokkos::sub3(point,xcmt,delta);
  MathExtraKokkos::cross3(omega,delta,vwall);
  vwall[0] += vcm[0];
  vwall[1] += vcm[1];
  vwall[2] += vcm[2];

  return true;
}

/* ----------------------------------------------------------------------
   same args and semantics as Geometry::rigid_recoil()
------------------------------------------------------------------------- */

KOKKOS_INLINE_FUNCTION
void rigid_recoil(int dim, double mpre, double mpost, const double *norm,
                  const double *vwall,
                  const double *vpre, double *v,
                  const double *point, double thit,
                  const double *xcm0, const double *vcm,
                  double invmass, const double *invinertia)
{
  int i,j,k;
  double r[3],jinf[3],jnew[3],jt[3],kn[3],vmodel[3],wrel[3];
  double rx[3][3],t[3][3],kmat[3][3],a[3][3],ainv[3][3];

  int ncomp = (dim == 2) ? 2 : 3;

  for (k = 0; k < 3; k++) {
    vmodel[k] = v[k];
    r[k] = point[k] - (xcm0[k] + vcm[k]*thit);
    jinf[k] = mpost*v[k] - mpre*vpre[k];
  }
  if (dim == 2) r[2] = jinf[2] = 0.0;
  if (dim == 1) r[2] = 0.0;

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

  double jn = MathExtraKokkos::dot3(jinf,norm);
  for (k = 0; k < 3; k++) jt[k] = jinf[k] - jn*norm[k];

  if (mpre == mpost &&
      MathExtraKokkos::lensq3(jt) <= EPSRECOIL*EPSRECOIL*jn*jn) {
    MathExtraKokkos::matvec(kmat,norm,kn);
    double scale = 1.0 / (1.0 + mpost*MathExtraKokkos::dot3(norm,kn));
    for (k = 0; k < 3; k++) jnew[k] = jinf[k] + (scale-1.0)*jn*norm[k];
  } else {
    for (i = 0; i < 3; i++)
      for (j = 0; j < 3; j++) a[i][j] = mpost*kmat[i][j];
    for (i = 0; i < 3; i++) a[i][i] += 1.0;
    MathExtraKokkos::invert3(a,ainv);
    MathExtraKokkos::matvec(ainv,jinf,jnew);
  }

  for (k = 0; k < ncomp; k++) v[k] = (jnew[k] + mpre*vpre[k]) / mpost;

  MathExtraKokkos::sub3(v,vwall,wrel);
  if (MathExtraKokkos::dot3(wrel,norm) < 0.0)
    for (k = 0; k < ncomp; k++) v[k] = vmodel[k];
}

}

#endif
