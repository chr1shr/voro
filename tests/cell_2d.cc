// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for single 2D Voronoi cells. They check the edge lengths
// and normal vectors of cells against exact values, and check that the
// vertices, neighbors, edge lengths, and normals are all listed in the same
// counter-clockwise order, both from the vector routines and from
// output_custom.

#include <string>
#include <vector>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// The tolerance used for comparisons with exact values
const double tol=1e-13;

// Checks the edge lengths and normals of a cell against lists of exact
// values, which start at the first vertex of the cell and go
// counter-clockwise around it.
void check_edges(voronoicell_base_2d &c,int n,const double *el_ex,const double *nor_ex) {
    std::vector<double> el,nor;
    c.edge_lengths(el);
    c.normals(nor);
    check(int(el.size())==n,"one edge length per edge");
    check(int(nor.size())==2*n,"one normal vector per edge");
    if(int(el.size())!=n||int(nor.size())!=2*n) return;
    double sum=0;
    for(int k=0;k<n;k++) {
        check_close(el[k],el_ex[k],tol,"edge length");
        check_close(nor[2*k],nor_ex[2*k],tol,"normal vector x component");
        check_close(nor[2*k+1],nor_ex[2*k+1],tol,"normal vector y component");
        sum+=el[k];
    }
    check_close(sum,c.perimeter(),tol,"edge lengths add up to the perimeter");
}

// Checks the edges of a unit square, and of a square with one corner cut
// off.
void test_square() {
    test_context="2D unit square";
    voronoicell_neighbor_2d c(4.);
    c.init(-0.5,0.5,-0.5,0.5);
    const double el_sq[4]={1,1,1,1},nor_sq[8]={0,-1,1,0,0,1,-1,0};
    check_edges(c,4,el_sq,nor_sq);

    // Cut the square [-1,1]^2 with the perpendicular bisector of the origin
    // and (1,1), which is the line x+y=1. This removes the corner (1,1) and
    // adds the vertices (1,0) and (0,1).
    test_context="2D square with a corner cut off";
    c.init(-1,1,-1,1);
    check(c.plane(1,1),"the cut leaves part of the cell");
    const double h=sqrt(0.5);
    const double el_cut[5]={2,1,2*h,1,2},nor_cut[10]={0,-1,1,0,h,h,0,1,-1,0};
    check_edges(c,5,el_cut,nor_cut);
}

// Prints information about a cell using output_custom, and reads back all of
// the numbers that were printed, treating brackets and commas as spaces.
void custom_numbers(voronoicell_base_2d &c,const char *format,double x,double y,double r,std::vector<double> &out) {
    out.clear();
    FILE *fp=tmpfile();
    if(fp==NULL) {check(false,"temporary file can be opened");return;}
    c.output_custom(format,7,x,y,r,fp);
    rewind(fp);
    std::string s;
    int ch;
    while((ch=getc(fp))!=EOF) s+=(ch=='('||ch==')'||ch==',')?' ':char(ch);
    fclose(fp);
    std::istringstream is(s);
    double d;
    while(is >> d) out.push_back(d);
}

// Checks that two lists of numbers agree to within a relative tolerance.
bool lists_agree(std::vector<double> &a,std::vector<double> &b,double rtol) {
    if(a.size()!=b.size()) return false;
    for(unsigned int k=0;k<a.size();k++)
        if(fabs(a[k]-b[k])>rtol*(1+fabs(b[k]))) return false;
    return true;
}

// Cuts a square cell by the bisectors of many random particles, and then
// checks that the vertices, neighbors, edge lengths, and normals line up:
// edge k runs from vertex k to vertex k+1, its length and outward normal are
// entry k of edge_lengths() and normals(), and both of its ends lie on the
// bisector of the particle (or the wall) given by entry k of neighbors().
void test_order(test_rng &r) {
    test_context="2D cell ordering";
    const double gx=0.3,gy=-1.7;
    int bad_size=0,bad_sorted=0,bad_start=0,bad_area=0,bad_len=0,bad_nor=0,bad_nb=0,bad_out=0;
    for(int t=0;t<200;t++) {
        voronoicell_neighbor_2d c(16.);
        c.init(-1,1,-1,1);
        const int n=t%20;
        std::vector<double> q(2*n);
        for(int i=0;i<n;i++) {
            q[2*i]=r.rnd(-1.5,1.5);q[2*i+1]=r.rnd(-1.5,1.5);
            if(!c.nplane(q[2*i],q[2*i+1],i)) check(false,"cutting the cell does not delete it");
        }
        std::vector<double> v,vg,el,nor;
        std::vector<int> nb,nbs;
        c.vertices(v);c.vertices(gx,gy,vg);
        c.edge_lengths(el);c.normals(nor);
        c.neighbors(nb);c.neighbors_sorted(nbs);
        int m=c.p;
        if(int(v.size())!=2*m||int(vg.size())!=2*m||int(el.size())!=m||int(nor.size())!=2*m
           ||int(nb.size())!=m) {bad_size++;continue;}
        if(nbs!=nb) bad_sorted++;

        // The list starts at vertex 0
        if(v[0]!=0.5*c.pts[0]||v[1]!=0.5*c.pts[1]) bad_start++;

        // The vertices go counter-clockwise, so the signed area of the polygon
        // that they make is positive and equal to the cell area
        double ar=0;
        for(int k=0;k<m;k++) {
            int l=(k+1)%m;
            ar+=v[2*k]*v[2*l+1]-v[2*l]*v[2*k+1];
        }
        if(fabs(0.5*ar-c.area())>tol) bad_area++;

        for(int k=0;k<m;k++) {
            int l=(k+1)%m;
            double ax=v[2*k],ay=v[2*k+1],bx=v[2*l],by=v[2*l+1],
                   dx=bx-ax,dy=by-ay,len=sqrt(dx*dx+dy*dy),
                   nx=nor[2*k],ny=nor[2*k+1];
            if(fabs(vg[2*k]-gx-ax)>tol||fabs(vg[2*k+1]-gy-ay)>tol) bad_start++;
            if(fabs(len-el[k])>tol) bad_len++;

            // The normal has unit length, is perpendicular to the edge, and
            // points away from the particle, which is inside the cell. The
            // direction of a very short edge is not accurate, so the normals
            // of such edges are not checked.
            if(len<1e-6) continue;
            if(fabs(nx*nx+ny*ny-1)>tol||fabs(nx*dx+ny*dy)>tol*(1+len)
               ||nx*ax+ny*ay<=0) bad_nor++;

            // Both ends of the edge are on the bisector line between the
            // origin and the neighboring particle, or on the wall
            int j=nb[k];
            if(j>=0) {
                if(j>=n) {bad_nb++;continue;}
                double px=q[2*j],py=q[2*j+1],h=0.5*(px*px+py*py),pl=sqrt(px*px+py*py);
                if(fabs(ax*px+ay*py-h)>tol||fabs(bx*px+by*py-h)>tol) bad_nb++;
                if(fabs(nx-px/pl)>1e-10||fabs(ny-py/pl)>1e-10) bad_nb++;
            } else if(j>=-4) {

                // The walls of the initial square have IDs -1 to -4, for
                // the walls at x=-1, x=1, y=-1, and y=1, respectively
                double wx=j==-1?-1:(j==-2?1:0),wy=j==-3?-1:(j==-4?1:0);
                if(fabs(ax*wx+ay*wy-1)>tol||fabs(bx*wx+by*wy-1)>tol
                   ||fabs(nx-wx)>tol||fabs(ny-wy)>tol) bad_nb++;
            } else bad_nb++;
        }

        // The output_custom codes list the same information in the same order,
        // both with the default precision and with a given precision
        std::vector<double> out,vd(nb.begin(),nb.end());
        custom_numbers(c,"%p",gx,gy,0,out);if(!lists_agree(out,v,1e-5)) bad_out++;
        custom_numbers(c,"%P",gx,gy,0,out);if(!lists_agree(out,vg,1e-5)) bad_out++;
        custom_numbers(c,"%e",gx,gy,0,out);if(!lists_agree(out,el,1e-5)) bad_out++;
        custom_numbers(c,"%l",gx,gy,0,out);if(!lists_agree(out,nor,1e-5)) bad_out++;
        custom_numbers(c,"%n",gx,gy,0,out);if(!lists_agree(out,vd,0)) bad_out++;
        custom_numbers(c,"%.17p",gx,gy,0,out);if(!lists_agree(out,v,1e-15)) bad_out++;
        custom_numbers(c,"%.17P",gx,gy,0,out);if(!lists_agree(out,vg,1e-15)) bad_out++;
        custom_numbers(c,"%.17e",gx,gy,0,out);if(!lists_agree(out,el,1e-15)) bad_out++;
        custom_numbers(c,"%.17l",gx,gy,0,out);if(!lists_agree(out,nor,1e-15)) bad_out++;
    }
    check(bad_size==0,"the lists have one entry per vertex or edge");
    check(bad_sorted==0,"neighbors_sorted() gives the same result as neighbors()");
    check(bad_start==0,"the vertex lists start at vertex 0");
    check(bad_area==0,"the vertices are listed counter-clockwise");
    check(bad_len==0,"edge k of edge_lengths() joins vertices k and k+1");
    check(bad_nor==0,"normal k of normals() is the outward normal of edge k");
    check(bad_nb==0,"neighbor k of neighbors() is the neighbor across edge k");
    check(bad_out==0,"output_custom lists the vertices and edges in the same order");
}

// Checks that output_custom applies a given precision to every code that
// prints a floating point number, and also accepts a precision for the codes
// that print integers.
void test_precision() {
    test_context="2D output_custom with a precision";
    voronoicell_neighbor_2d c(4.);
    c.init(-0.5,0.5,-0.5,0.5);
    c.nplane(0.4,0.3,12);
    std::vector<double> out,vd;
    const double x=0.123456789,y=0.987654321,r=1.23456789;
    custom_numbers(c,"%.3r",x,y,r,out);
    check(out.size()==1&&out[0]==1.23,"%.3r prints the radius to three digits");
    custom_numbers(c,"%.2x %.2y %.2q",x,y,r,out);
    check(out.size()==4&&out[0]==0.12&&out[1]==0.99&&out[2]==0.12&&out[3]==0.99,
          "%.2x, %.2y, and %.2q print the position to two digits");
    custom_numbers(c,"%.4i %.4w %.4g",x,y,r,out);
    check(out.size()==3&&out[0]==7&&out[1]==c.p&&out[2]==c.p,
          "%.4i, %.4w, and %.4g print the ID and the numbers of vertices and edges");
    std::vector<int> nb;
    c.neighbors(nb);
    vd.assign(nb.begin(),nb.end());
    custom_numbers(c,"%.4n",x,y,r,out);
    check(lists_agree(out,vd,0),"%.4n prints the neighbors");

    // A cell without neighbor information prints nothing for the neighbors
    voronoicell_2d d(4.);
    d.init(-0.5,0.5,-0.5,0.5);
    custom_numbers(d,"%n %.4n %w",x,y,r,out);
    check(out.size()==1&&out[0]==4,"a cell without neighbor information prints no neighbors");
}

// Checks that the routines give empty results for a cell that has not been
// initialized, or that has been removed entirely by a cut, and that such a
// cell can be copied.
template<class v_cell>
void check_empty(v_cell &c,const char *msg) {
    std::vector<double> v,el,nor,out;
    std::vector<int> nb;
    double cx,cy;
    c.vertices(v);c.edge_lengths(el);c.normals(nor);c.neighbors(nb);
    c.centroid(cx,cy);
    check(c.p==0&&v.empty()&&el.empty()&&nor.empty()&&nb.empty(),msg);
    check(c.area()==0&&c.perimeter()==0&&c.max_radius_squared()==0&&cx==0&&cy==0
          &&c.second_moment()==0,"an empty cell has zero area, perimeter, and moments");
    custom_numbers(c,"%w %a %E %m %c %C %p %P %e %l %n %.4p %.4P %.4e %.4l %.4n",1,2,0,out);
    check(out.size()==8&&out[0]==0&&out[6]==1&&out[7]==2,"output_custom prints an empty cell");
    v_cell d(c);
    check(d.p==0,"a copy of an empty cell is empty");
    check(!c.nplane(0.1,0.2,0.05,3)&&c.p==0,"cutting an empty cell leaves it empty");
}

// Tests empty cells, of both types.
void test_empty() {
    test_context="2D empty cells";
    voronoicell_2d c(4.);
    voronoicell_neighbor_2d cn(4.);
    check_empty(c,"a cell that has not been initialized is empty");
    check_empty(cn,"a cell with neighbor information that has not been initialized is empty");

    // A line that is on the far side of every vertex removes the whole cell
    c.init(-1,1,-1,1);
    check(!c.nplane(1,0,-10,0),"a cut can remove the whole cell");
    check_empty(c,"a cell that has been removed by a cut is empty");
    cn.init(-1,1,-1,1);
    check(!cn.nplane(1,0,-10,0),"a cut can remove the whole cell with neighbor information");
    check_empty(cn,"a cell with neighbor information that has been removed by a cut is empty");

    // An empty cell can be initialized and used again
    c.init(-1,1,-1,1);
    check_close(c.area(),4,tol,"an empty cell can be initialized again");
}

int main() {
    test_rng r(17);
    test_empty();
    test_precision();
    test_square();
    test_order(r);
    return test_summary("cell_2d");
}
