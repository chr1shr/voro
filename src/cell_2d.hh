// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file cell_2d.hh
 * \brief Header file for the voronoicell_2d and related classes. */

#ifndef VOROPP_CELL_2D_HH
#define VOROPP_CELL_2D_HH

#include <cstdio>
#include <vector>

#include "config.hh"
#include "common.hh"

namespace voro {

/** \brief A class representing a single two-dimensional Voronoi cell.
 *
 * This class represents a single 2D Voronoi cell as a convex polygon. It
 * contains routines for initializing the cell as a rectangle, and for cutting
 * the cell by lines, which forms the key step of the Voronoi cell
 * computation. It also contains routines for computing statistics about the
 * cell, and for outputting it in several formats.
 *
 * The vertices are stored in the pts array, at twice their true positions
 * relative to the particle. They are joined into a single loop by the ed
 * array: for vertex k, ed[2*k] is the next vertex counter-clockwise around
 * the cell, and ed[2*k+1] is the previous one. The order in which the
 * vertices are stored is arbitrary, and changes as the cell is cut.
 *
 * All of the routines that return or print one entry per vertex or per edge
 * use the same order. The vertices are listed counter-clockwise around the
 * cell, starting at vertex 0 and following ed[2*k]. Edge k is the edge from
 * vertex k to vertex k+1 in this order, and the last edge joins the last
 * vertex back to the first. Hence entry k of the lists returned by
 * vertices(), edge_lengths(), normals(), and neighbors() all refer to the
 * same edge, and the same holds for the \%p, \%P, \%e, \%l, and \%n codes of
 * output_custom().
 *
 * This class is not intended for direct use, but forms the base of the
 * voronoicell_2d and voronoicell_neighbor_2d classes, which extend it based
 * on whether the IDs of neighboring particles need to be tracked. */
class voronoicell_base_2d {
    public:
        /** This holds the current size of the ed and pts arrays. If more
         * vertices are created than can fit in these arrays, then they
         * are dynamically extended using the add_memory_vertices routine. */
        int current_vertices;
        /** This sets the size of the current delete stack. */
        int current_delete_size;
        /** The total number of vertices in the current cell, which is also
         * the number of edges. */
        int p;
        /** A tolerance (specified as a squared length) used to identify when a
         * vertex should be treated as being exactly on a cutting plane. */
		const double tol;
        /** An array with size 2*current_vertices holding information about
         * the edge connections between vertices. For vertex k, ed[2*k] is the
         * next vertex counter-clockwise around the cell, and ed[2*k+1] is the
         * previous vertex. */
        int *ed;
        /** An array with size 2*current_vertices for holding the positions of
         * the vertices, relative to the particle and multiplied by two. */
        double *pts;
        voronoicell_base_2d(double max_len_sq);
        voronoicell_base_2d(voronoicell_base_2d *cp);
        ~voronoicell_base_2d();
        void init_base(double xmin,double xmax,double ymin,double ymax);
        void draw_gnuplot(double x,double y,FILE *fp=stdout);
        /** Outputs the edges of the Voronoi cell in Gnuplot format to a
         * file.
         * \param[in] (x,y) a displacement vector to be added to the cell's
         *                  position.
         * \param[in] filename the file to write to. */
        inline void draw_gnuplot(double x,double y,const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_gnuplot(x,y,fp);
            fclose(fp);
        }
        void draw_pov(double x,double y,FILE *fp=stdout);
        /** Outputs the edges of the Voronoi cell in POV-Ray format to a file,
         * displacing the cell by given vector.
         * \param[in] (x,y) a displacement vector to be added to the cell's
         *                  position.
         * \param[in] filename the file to write to. */
        inline void draw_pov(double x,double y,const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_pov(x,y,fp);
            fclose(fp);
        }
        void output_custom(const char *format,int i,double x,double y,double r,FILE *fp=stdout);
        /** Outputs a line containing custom information about the Voronoi
         * cell to a file. The output format is specified using an input
         * string with control sequences similar to the standard C printf()
         * routine.
         * \param[in] format the format of the output lines, using control
         *                   sequences to denote the different cell statistics.
         * \param[in] i the ID of the particle associated with this Voronoi
         *              cell.
         * \param[in] (x,y) the position of the particle associated with this
         *                  Voronoi cell.
         * \param[in] r a radius associated with the particle.
         * \param[in] filename the file to write to. */
        inline void output_custom(const char *format,int i,double x,double y,double r,const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            output_custom(format,i,x,y,r,fp);
            fclose(fp);
        }
        template<class vc_class>
        bool nplane(vc_class &vc,double x,double y,double rs,int p_id);
        template<class vc_class>
        bool nplane_cut(vc_class &vc,double x,double y,double rsq,int p_id,double u,int up);
        bool plane_intersects(double x,double y,double rs);
        /** Tests whether a cutting line intersects the Voronoi cell. In 2D
         * this is the same as plane_intersects(), and it is provided so that
         * the cell computation code has the same form as in 3D.
         * \param[in] (x,y) the normal vector to the line.
         * \param[in] rs the position of the line along the normal vector.
         * \return True if the line intersects the cell, false otherwise. */
        inline bool plane_intersects_guess(double x,double y,double rs) {
            return plane_intersects(x,y,rs);
        }
        double max_radius_squared();
        double perimeter();
        double area();
        void vertices(std::vector<double> &v);
        void output_vertices(FILE *fp=stdout);
        void output_vertices(int pr,FILE *fp=stdout);
        void vertices(double x,double y,std::vector<double> &v);
        void output_vertices(double x,double y,FILE *fp=stdout);
        void output_vertices(int pr,double x,double y,FILE *fp=stdout);
        void edge_lengths(std::vector<double> &vd);
        void normals(std::vector<double> &vd);
        void centroid(double &cx,double &cy);
        double second_moment();
        void second_moment(double *m);
        /** Returns the IDs of the neighbors of the cell. Since this class
         * does not record neighbor information, the list is empty; the
         * voronoicell_neighbor_2d class overrides this routine.
         * \param[out] v the vector to store the results in. */
        virtual void neighbors(std::vector<int> &v) {v.clear();}
        /** Returns the IDs of the neighbors of the cell. This is the same as
         * neighbors(), and is kept for compatibility.
         * \param[out] v the vector to store the results in. */
        virtual void neighbors_sorted(std::vector<int> &v) {v.clear();}
    protected:
        /** Computes the position of a Voronoi cell vertex relative to a
         * cutting line. The result is positive if the vertex is on the far
         * side of the line, and should be removed by the cut.
         * \param[in] (x,y) the normal vector to the line.
         * \param[in] rsq the position of the line along the normal vector,
         *                as described in nplane().
         * \param[in] qp the index of the vertex to consider.
         * \return The position of the vertex relative to the line, measured
         * along the normal vector and multiplied by twice the length of the
         * normal vector. */
        inline double pos(double x,double y,double rsq,int qp) {
            return x*pts[2*qp]+y*pts[2*qp+1]-rsq;
        }
    private:
        template<class vc_class>
        void add_memory_vertices(vc_class &vc);
        void add_memory_ds(int *&stackp);
        /** The delete stack, used to store the vertices that are deleted
         * during the plane cutting procedure. */
        int *ds;
        /** A pointer to the end of the delete stack, used to detect when it is
         * full. */
        int *stacke;
};

/** \brief Extension of the voronoicell_base_2d class to represent a 2D
 * Voronoi cell without neighbor information.
 *
 * This class is an extension of the voronoicell_base_2d class, in cases when
 * it is not necessary to track the IDs of neighboring particles associated
 * with each edge of the Voronoi cell. */
class voronoicell_2d : public voronoicell_base_2d {
    public:
        using voronoicell_base_2d::nplane;
        voronoicell_2d() : voronoicell_base_2d(default_length*default_length) {}
        voronoicell_2d(double max_len_sq_) : voronoicell_base_2d(max_len_sq_) {}
        voronoicell_2d(voronoicell_2d &c_) :
            voronoicell_base_2d((voronoicell_base_2d*) &c_) {}
        template<class c_class>
        voronoicell_2d(c_class &con) : voronoicell_base_2d(con.max_len_sq) {}
        inline bool nplane(double x,double y,double rs,int p_id) {
            return nplane(*this,x,y,rs,0);
        }
        inline bool nplane(double x,double y,int p_id) {
            double rs=x*x+y*y;
            return nplane(*this,x,y,rs,0);
        }
        inline bool plane(double x,double y,double rs) {
            return nplane(*this,x,y,rs,0);
        }
        inline bool plane(double x,double y) {
            double rs=x*x+y*y;
            return nplane(*this,x,y,rs,0);
        }
        inline void init(double xmin,double xmax,double ymin,double ymax) {
            init_base(xmin,xmax,ymin,ymax);
        }
        /** Labels the initial edges in periodic directions with a particle
         * ID. This class doesn't record neighbor information, so the routine
         * does nothing.
         * \param[in] (xp,yp) whether each direction is periodic.
         * \param[in] id the particle ID. */
        inline void init_periodic_ids(bool xp,bool yp,int id) {}
    private:
        inline void n_add_memory_vertices(int ocv) {}
        inline void n_copy(int a,int b) {}
        inline void n_set(int a,int id) {}
        friend class voronoicell_base_2d;
};

/** \brief Extension of the voronoicell_base_2d class to represent a 2D
 * Voronoi cell with neighbor information.
 *
 * This class is an extension of the voronoicell_base_2d class, in cases when
 * the IDs of neighboring particles associated with each edge of the Voronoi
 * cell need to be tracked. It contains an additional array, ne, for storing
 * this information. */
class voronoicell_neighbor_2d : public voronoicell_base_2d {
    public:
        using voronoicell_base_2d::nplane;
        voronoicell_neighbor_2d() :
            voronoicell_base_2d(default_length*default_length),
            ne(new int[init_vertices]) {}
        voronoicell_neighbor_2d(double max_len_sq_) :
            voronoicell_base_2d(max_len_sq_),
            ne(new int[init_vertices]) {}
        voronoicell_neighbor_2d(voronoicell_neighbor_2d &c_);
        template<class c_class>
        voronoicell_neighbor_2d(c_class &con) :
            voronoicell_base_2d(con.max_len_sq), ne(new int[init_vertices]) {}
        /** An array with size current_vertices holding the neighbor
         * information. For vertex k, ne[k] is the ID of the particle or wall
         * on the other side of the edge from vertex k to vertex ed[2*k]. */
        int *ne;
        ~voronoicell_neighbor_2d() {delete [] ne;}
        inline bool nplane(double x,double y,double rs,int p_id) {
            return nplane(*this,x,y,rs,p_id);
        }
        inline bool nplane(double x,double y,int p_id) {
            double rs=x*x+y*y;
            return nplane(*this,x,y,rs,p_id);
        }
        inline bool plane(double x,double y,double rs) {
            return nplane(*this,x,y,rs,0);
        }
        inline bool plane(double x,double y) {
            double rs=x*x+y*y;
            return nplane(*this,x,y,rs,0);
        }
        void init(double xmin,double xmax,double ymin,double ymax);
        /** Labels the initial edges in periodic directions with a particle
         * ID. It must be called straight after init(). In a periodic
         * direction, the initial edges are the bisectors with the particle's
         * own periodic images, so they get its ID rather than a wall ID.
         * \param[in] (xp,yp) whether each direction is periodic.
         * \param[in] id the particle ID. */
        inline void init_periodic_ids(bool xp,bool yp,int id) {
            if(xp) ne[1]=ne[3]=id;
            if(yp) ne[0]=ne[2]=id;
        }
        virtual void neighbors(std::vector<int> &v);
        virtual void neighbors_sorted(std::vector<int> &v);
    private:
        inline void n_add_memory_vertices(int ocv);
        inline void n_copy(int a,int b) {ne[a]=ne[b];}
        inline void n_set(int a,int id) {ne[a]=id;}
        friend class voronoicell_base_2d;
};

}
#endif
