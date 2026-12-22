// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for single Voronoi cells. The computed quantities (volume,
// area, centroid, and so on) are compared with exact formulas
// for boxes and with independent calculations for randomly cut cells.

#include <vector>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

const double tol=1e-12;

// Checks a 3D box cell against exact formulas.
void test_box_3d() {
	const double xa=-1,xb=2,ya=-0.5,yb=1,za=-2,zb=0.5;
	voronoicell c;
	c.init(xa,xb,ya,yb,za,zb);
	double V=(xb-xa)*(yb-ya)*(zb-za);
	check_close(c.volume(),V,tol,"box volume");
	check_close(c.surface_area(),2*((xb-xa)*(yb-ya)+(xb-xa)*(zb-za)+(yb-ya)*(zb-za)),tol,"box surface area");
	double cx,cy,cz;
	c.centroid(cx,cy,cz);
	check_close(cx,0.5*(xa+xb),tol,"box centroid x");
	check_close(cy,0.5*(ya+yb),tol,"box centroid y");
	check_close(cz,0.5*(za+zb),tol,"box centroid z");
	check(c.number_of_faces()==6,"box has six faces");
	check(c.p==8,"box has eight vertices");
	check(c.number_of_edges()==12,"box has twelve edges");

	// The solid angles of the faces, seen from the particle inside the cell,
	// add up to the full solid angle 4*pi
	const double pi=3.1415926535897932384626433832795;
	std::vector<double> sa;
	c.solid_angles(sa);
	double sas=0;
	for(unsigned int i=0;i<sa.size();i++) sas+=sa[i];
	check(sa.size()==6,"box has six solid angles");
	check_close(sas,4*pi,tol,"box solid angles add up to 4*pi");
	voronoicell cube;
	cube.init(-1,1,-1,1,-1,1);
	cube.solid_angles(sa);
	check_close(sa[0],4*pi/6,tol,"each face of a centered cube subtends 4*pi/6");

	// The largest squared distance to a vertex, measured from the particle
	// at the origin. The function returns four times the value.
	check_close(c.max_radius_squared(),4*(4+1+4),tol,"box max radius squared");

	// Cut the box with the plane x=0.5, and check that the volume changes
	// by the expected amount
	c.plane(1,0,0);
	check_close(c.volume(),(0.5-xa)*(yb-ya)*(zb-za),tol,"cut box volume");
}

// Checks a cube with one corner cut off by a diagonal plane.
void test_corner_cut() {
	voronoicell_neighbor c;
	c.init(-1,1,-1,1,-1,1);

	// The plane x+y+z=1.5 cuts off a tetrahedron of side 1.5 from the corner
	// at (1,1,1)
	c.nplane(1,1,1,10);
	check_close(c.volume(),8-1.5*1.5*1.5/6,tol,"corner cut volume");
	check(c.number_of_faces()==7,"corner cut has seven faces");
	check(c.p==10,"corner cut has ten vertices");
	std::vector<int> nb;
	c.neighbors(nb);
	bool found=false;
	for(unsigned int i=0;i<nb.size();i++) if(nb[i]==10) found=true;
	check(found,"corner cut records the neighbor ID of the new face");
	std::vector<double> fa;
	c.face_areas(fa);
	double area_cut=0;
	for(unsigned int i=0;i<nb.size();i++) if(nb[i]==10) area_cut=fa[i];
	check_close(area_cut,sqrt(3.)/4*2*1.5*1.5,tol,"corner cut face area");
}

// Computes the volume and second moment of a cell from its faces, using the
// divergence theorem. This provides a check that is independent of the
// tetrahedral decomposition in the library. The cell must contain the origin.
void face_integrals(voronoicell_neighbor &c,double &vol,double &smom,double &sarea) {
	std::vector<int> fv;
	std::vector<double> v,nrm;
	c.face_vertices(fv);
	c.vertices(v);
	c.normals(nrm);
	vol=smom=sarea=0;
	unsigned int k=0;
	for(int f=0;k<fv.size();f++) {
		int n=fv[k];
		const double *a=&v[3*fv[k+1]];
		double d=a[0]*nrm[3*f]+a[1]*nrm[3*f+1]+a[2]*nrm[3*f+2];

		// Triangulate the face as a fan from its first vertex, and add up the
		// area and the integral of |x|^2 over each triangle
		double area=0,q=0;
		for(int i=2;i<n;i++) {
			const double *b=&v[3*fv[k+i]],*e=&v[3*fv[k+i+1]];
			double ux=b[0]-a[0],uy=b[1]-a[1],uz=b[2]-a[2];
			double wx=e[0]-a[0],wy=e[1]-a[1],wz=e[2]-a[2];
			double cx=uy*wz-uz*wy,cy=uz*wx-ux*wz,cz=ux*wy-uy*wx;
			double at=0.5*sqrt(cx*cx+cy*cy+cz*cz);
			double aa=a[0]*a[0]+a[1]*a[1]+a[2]*a[2],bb=b[0]*b[0]+b[1]*b[1]+b[2]*b[2],
				   ee=e[0]*e[0]+e[1]*e[1]+e[2]*e[2],ab=a[0]*b[0]+a[1]*b[1]+a[2]*b[2],
				   be=b[0]*e[0]+b[1]*e[1]+b[2]*e[2],ea=e[0]*a[0]+e[1]*a[1]+e[2]*a[2];
			area+=at;
			q+=at/6*(aa+bb+ee+ab+be+ea);
		}

		// Since div(x)=3 and div(|x|^2 x)=5|x|^2, the volume is the sum of
		// d*area/3 and the second moment is the sum of d*q/5
		vol+=d*area/3;
		smom+=d*q/5;
		sarea+=area;
		k+=n+1;
	}
}

// Cuts cells with random planes and checks the volume and surface
// area against the face integrals.
void test_random_cuts() {
	test_rng r(12345);
	int bad=0;
	for(int t=0;t<200;t++) {
		voronoicell_neighbor c;
		c.init(-1,1,-1,1,-1,1);
		int ncut=1+r.irnd(60);
		for(int i=0;i<ncut;i++) {
			double x=r.rnd(-1,1),y=r.rnd(-1,1),z=r.rnd(-1,1),s=r.rnd(0.3,2.5);
			double l=sqrt(x*x+y*y+z*z);
			if(l<1e-3) continue;
			s/=l;
			c.nplane(x*s,y*s,z*s,i);
		}
		double vol,smom,sarea;
		face_integrals(c,vol,smom,sarea);

		// The particle is inside the cell, so the solid angles of the faces
		// add up to 4*pi
		std::vector<double> sa;
		c.solid_angles(sa);
		double sas=0;
		for(unsigned int i=0;i<sa.size();i++) sas+=sa[i];
		if(fabs(sas-4*3.1415926535897932384626433832795)>1e-11) bad++;
		double vs=c.volume(),as=c.surface_area();
		if(fabs(vol-vs)>1e-12*vs||fabs(sarea-as)>1e-12*as) {
			if(bad<3) printf("  cell %d: volume %.17g vs %.17g\n",t,vs,vol);
			bad++;
		}
	}
	check(bad==0,"random cuts agree with face integrals");
}

int main() {
	test_box_3d();
	test_corner_cut();
	test_random_cuts();
	return test_summary("cell_geometry");
}
