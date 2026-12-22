// Voro++, a 3D cell-based Voronoi library

// Regression tests for unusual inputs and for memory errors fixed in version
// 0.5.0: non-finite and huge coordinates, cells with many vertices on a plane,
// copying cells, particle orderings, the periodic containers, and walls at
// small length scales. They are most useful when they are compiled with
// -fsanitize=address,undefined.

#include <vector>
#include <limits>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

const double pi=3.1415926535897932384626433832795;
const double nan_=std::numeric_limits<double>::quiet_NaN();
const double inf_=std::numeric_limits<double>::infinity();

// Tests that non-finite and huge coordinates are rejected by all containers.
void test_bad_coordinates() {
	test_context="non-finite and huge coordinates";
	double rx,ry,rz;int pid;
	for(int prd=0;prd<2;prd++) {
		container con(0,1,0,1,0,1,5,5,5,prd,prd,prd,8);
		con.put(0,0.5,0.5,nan_);
		con.put(1,inf_,0.5,0.5);
		con.put(2,0.5,-inf_,0.5);
		con.put(3,1e300,0.5,0.5);
		con.put(4,0.5,5e8,0.5);
		con.put(5,0.2,0.3,0.4);
		check(con.total_particles()==1,"bad particles are rejected");
		check(!con.find_voronoi_cell(nan_,0.5,0.5,rx,ry,rz,pid),"find_voronoi_cell rejects NaN");
		check_close(con.sum_cell_volumes(),1,1e-12,"remaining particle fills the container");
	}
	container_periodic con(1,0.2,1,0.1,-0.3,1,3,3,3,8);
	int ai,aj,ak;
	con.put(0,nan_,0,0);
	con.put(1,0,inf_,0);
	con.put(2,0,0,1e300,ai,aj,ak);
	con.put(3,0,0,5e8);
	con.put(4,1000.25,-20.5,30.75);
	check_close(con.sum_cell_volumes(),1,1e-12,"container_periodic keeps only the finite particle");
	check(!con.find_voronoi_cell(0,nan_,0,rx,ry,rz,pid),"container_periodic find_voronoi_cell rejects NaN");
}

// Makes a prism whose top and bottom faces are regular polygons with n sides.
void make_prism(voronoicell &c,int n) {
	c.init(-2,2,-2,2,-0.5,0.5);
	for(int i=0;i<n;i++) {
		double th=2*pi*(i+0.5)/n;
		c.plane(2*cos(th),2*sin(th),0);
	}
}

// Tests cutting a prism with planes that pass through all of the vertices of
// the top or bottom face. This makes the search stacks grow.
void test_many_vertices() {
	test_context="many vertices on a plane";
	for(int n=100;n<=1600;n*=2) {
		voronoicell c(16.),d(16.),e(16.);
		double v=n*tan(pi/n);
		make_prism(c,n);
		check_close(c.volume(),v,1e-10,"prism volume");
		check(c.plane(0,0,2),"a plane above the top face doesn't delete the cell");
		check_close(c.volume(),v,1e-10,"a plane above the top face changes nothing");
		make_prism(d,n);
		check(!d.plane(0,0,1,-1),"a plane on the bottom face deletes the cell");
		make_prism(e,n);e.plane(0,0,0.5);
		check_close(e.volume(),0.75*v,1e-10,"cutting off the top quarter");
	}
}

// Tests the searches for the highest and lowest vertices, when they have to
// pass through several vertices at the same height. The vertex positions are
// edited directly, so that a vertex D can only be reached that way.
void test_plateau_search() {
	test_context="search through vertices at the same height";
	for(int k=0;k<2;k++) {
		voronoicell c(16.);
		c.init(-1,1,-1,1,-1,1);
		c.plane(-1,1,1,5);
		int i,l=-1;
		for(i=0;i<c.p;i++) if(c.pts[4*i]==-2&&c.pts[4*i+1]==1&&c.pts[4*i+2]==2) l=i;
		check(l>=0,"vertex D is found");
		if(l<0) return;
		c.pts[4*l+1]=-3;c.pts[4*5+1]=-1.6;
		if(k==0) {
			check(c.plane(0,-1,0,2.5),"the cell isn't deleted");
			double m=0;
			for(i=0;i<c.p;i++) if(-0.5*c.pts[4*i+1]>m) m=-0.5*c.pts[4*i+1];
			check_close(m,1.25,1e-12,"vertex D is cut off");
		} else check(c.plane(0,1,0,-2.5),"the part of the cell near vertex D is kept");
	}
}

// Tests assigning between cells whose memory has grown by different amounts.
// Cutting a cone-like cell gives a vertex of high order.
void test_copy() {
	test_context="copying cells";
	voronoicell_neighbor big(4.),small(4.);
	big.init(-2,2,-2,2,-1,1);
	small.init(-1,1,-1,1,-1,1);
	const int n=150;
	for(int i=0;i<n;i++) big.nplane(cos(2*pi*i/n),sin(2*pi*i/n),1,1,i);
	double v=big.volume();
	voronoicell_neighbor c(4.);
	c=big;check_close(c.volume(),v,1e-12,"copy of the large cell");
	c=small;check_close(c.volume(),8,1e-12,"copy of a small cell into a large one");
	c.nplane(1,1,1,1);
	check(c.volume()<8,"the copied cell can be cut");
	c=big;check_close(c.volume(),v,1e-12,"second copy of the large cell");
	voronoicell e(4.);
	e.init_octahedron(1);
	voronoicell f(4.);f=e;
	check_close(f.volume(),4/3.,1e-12,"copy of an octahedron");
}

// Tests particle orderings whose memory needs to grow, with both odd and even
// initial sizes.
void test_ordering() {
	test_context="particle_order";
	for(int sz=1;sz<6;sz++) {
		container con(0,1,0,1,0,1,3,3,3,false,false,false,1);
		particle_order po(sz);
		test_rng r(sz);
		for(int i=0;i<100;i++) con.put(po,i,r.rnd(),r.rnd(),r.rnd());
		c_loop_order cl(con,po);
		int k=0;bool ok=true;
		if(cl.start()) do ok=ok&&cl.pid()==k++; while(cl.inc());
		check(ok&&k==100,"particles are visited in insertion order");
	}
}

// Computes the total volume of the cells in a periodic container.
template<class c_class>
double total_volume(c_class &con) {
	voronoicell c;double v=0;
	c_loop_all_periodic cl(con);
	if(cl.start()) do if(con.compute_cell(c,cl)) v+=c.volume(); while(cl.inc());
	return v;
}

// Tests the periodic containers, including adding particles and computing
// ghost cells after the periodic images have been created.
void test_periodic() {
	test_context="container_periodic";
	const double bx=1.2,bxy=0.4,by=0.9,bxz=-0.3,byz=0.35,bz=1.1,V=bx*by*bz;
	for(int n=1;n<=300;n=2*n+1) {
		int nb=int(pow(n/5.6,1/3.))+1;
		container_periodic con(bx,bxy,by,bxz,byz,bz,nb,nb,nb,1),ref(bx,bxy,by,bxz,byz,bz,nb,nb,nb,1);
		container_periodic_poly conp(bx,bxy,by,bxz,byz,bz,nb,nb,nb,1);
		test_rng r(n);
		int i;
		for(i=0;i<n;i++) {
			double x=r.rnd(-3,3),y=r.rnd(-3,3),z=r.rnd(-3,3),s=r.rnd(0,0.1);
			con.put(i,x,y,z);ref.put(i,x,y,z);conp.put(i,x,y,z,s);
		}
		check_close(total_volume(con),V,1e-10,"volumes add up");
		check_close(total_volume(conp),V,1e-10,"radical volumes add up");

		// The ghost cell should match the cell of a real particle at the
		// same position, and leave the container unchanged
		double x=r.rnd(),y=r.rnd(),z=r.rnd();
		voronoicell c,d;
		check(con.compute_ghost_cell(c,x,y,z)&&conp.compute_ghost_cell(d,x,y,z,0.05),"ghost cells are computed");
		check_close(total_volume(con),V,1e-10,"volumes add up after a ghost cell");
		check_close(total_volume(conp),V,1e-10,"radical volumes add up after a ghost cell");
		ref.put(n,x,y,z);
		c_loop_all_periodic cl(ref);
		double w=-1;
		if(cl.start()) do if(cl.pid()==n&&ref.compute_cell(d,cl)) w=d.volume(); while(cl.inc());
		check_close(c.volume(),w,1e-10,"the ghost cell matches a real cell");

		// Add more particles after the images have been created
		for(;i<2*n;i++) {
			double x=r.rnd(-3,3),y=r.rnd(-3,3),z=r.rnd(-3,3);
			con.put(i,x,y,z);conp.put(i,x,y,z,0.05);
		}
		check_close(total_volume(con),V,1e-10,"volumes add up after adding particles");
		check_close(total_volume(conp),V,1e-10,"radical volumes add up after adding particles");
	}

	// Two particles that are very close together should be accepted
	container_periodic con(1,0,1,0,0,1,2,2,2,8);
	con.put(0,0.5,0.5,0.5);con.put(1,0.500001,0.5,0.5);
	check_close(total_volume(con),1,1e-9,"nearby particles are accepted");
}

// Tests the normal vectors of small faces.
void test_normals() {
	test_context="normals of small faces";
	voronoicell c(4.);
	c.init(-1,1,-1,1,-1,1);
	const double e=1e-4,s=3-e;
	c.plane(1,1,1,2*s);
	std::vector<double> v;
	c.normals(v);
	bool ok=v.size()==21;
	for(unsigned int i=0;i<v.size();i+=3) if(fabs(v[i]*v[i]+v[i+1]*v[i+1]+v[i+2]*v[i+2]-1)>1e-9) ok=false;
	check(ok,"every face has a unit normal vector");
}

// Tests curved walls at different length scales, with some particles at or
// very near the center.
void test_walls() {
	test_context="walls";
	double vr[2]={0,0};
	for(int k=0;k<4;k++) {
		const double L=pow(10.,2-2*k);
		for(int w=0;w<2;w++) {
			container con(-L,L,-L,L,-L,L,4,4,4,false,false,false,8);
			wall_sphere ws(0,0,0,L);
			wall_cylinder wc(0,0,0,0,0,1,L);
			if(w==0) con.add_wall(ws);
			else con.add_wall(wc);
			test_rng r(9);
			for(int n=0;n<500;) {
				double x=r.rnd(-L,L),y=r.rnd(-L,L),z=r.rnd(-L,L);
				if(con.point_inside(x,y,z)) con.put(n++,x,y,z);
			}
			con.put(500,0,0,0);con.put(501,1e-9*L,0,0.1*L);con.put(502,1e-4*L,0,-0.1*L);
			double v=con.sum_cell_volumes()/(L*L*L),ve=w==0?4*pi/3:2*pi;
			check(v>ve&&v<1.1*ve,"cells approximately fill the wall");
			if(k==0) vr[w]=v;
			else check_close(v,vr[w],1e-9,"the result doesn't depend on the length scale");
		}
	}
}

int main() {
	test_bad_coordinates();
	test_many_vertices();
	test_plateau_search();
	test_copy();
	test_ordering();
	test_periodic();
	test_normals();
	test_walls();
	return test_summary("robustness");
}
