/*
 * diffuse_core.h - C interface to the DISCUS suite (libdiffuse_core)
 *
 * Implemented in python/diffuse_capi.f90 (Fortran, bind(C)). Used by the
 * Python package through ctypes; usable from C, C++, Julia and others.
 * See migration/WP2_Binding_Decision.md (option B).
 *
 * Conventions
 *   - strings in : char array + length; no terminating zero needed
 *   - strings out: buffers of the sizes given below, blank padded, no zero
 *   - arrays     : pointer + size; the caller allocates
 *   - sizes      : int64_t; flags and codes: int (0 = ok, -1 = error)
 *   - one suite per process; calls must not overlap (no thread safety)
 *   - output goes to the process's stdout/stderr (capture it if needed)
 *   - library mode: an error never ends the process; the first error since
 *     dc_clear_error is kept for dc_last_error
 */
#ifndef DIFFUSE_CORE_H
#define DIFFUSE_CORE_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define DC_API_VERSION      9     /* 2: crystal out, 3: in, 4: ADPs, molecules, 5: sites,
                                     6: properties, 7: atom types, 8: neighbours,
                                     9: symmetry operations, site symmetry */
#define DC_ERR_CLASS_LEN    4     /* "COMM", "I/O ", "FORT" ...            */
#define DC_ERR_TEXT_LEN     45    /* standard message                      */
#define DC_ERR_MSGS_LEN     560   /* 7 extra lines of 80 characters        */
#define DC_MAX_LINE         1024  /* longest command line                  */
#define DC_SPCGR_LEN        16    /* space group symbol                    */
#define DC_NAME_LEN         4     /* atom type name                        */

int     dc_api_version(void);                 /* DC_API_VERSION of the library */

void    dc_init(void);                        /* once, before anything else    */
void    dc_reset(void);                       /* the suite command "reset"     */
void    dc_flush_output(void);                /* flush Fortran's stdout/stderr */

/* Run command lines separated by '\n' (a macro held in memory). Returns 0
 * when they ran (check dc_last_error for an error), else the length of the
 * longest line, which exceeds DC_MAX_LINE (nothing was run).               */
int64_t dc_run(const char *text, int64_t n);

/* Value of a DISCUS expression; 0 on error (see dc_last_error). About 12
 * significant digits: as many as DISCUS's expression evaluator keeps.       */
double  dc_value(const char *expr, int64_t n);
/* Set a user variable (declared with "variable real, name"). Built-in
 * arrays such as r[] are set with a command: dc_run("r[2] = 2.5").          */
void    dc_set_value(const char *var, int64_t n, double value);

void    dc_clear_error(void);
void    dc_last_error(int *num, int *type,
                      char cls[DC_ERR_CLASS_LEN], char text[DC_ERR_TEXT_LEN],
                      char msgs[DC_ERR_MSGS_LEN]);

void    dc_seed(int value);                   /* 0: seed from the clock        */
int64_t dc_random_size(void);
int     dc_get_random_state(int *state, int64_t n);   /* n = dc_random_size() */
int     dc_set_random_state(const int *state, int64_t n);

int     dc_data_sets(void);                   /* KUPLOT data sets loaded       */
int64_t dc_data_length(int ik);               /* points of set ik (1-based), -1 */
int     dc_get_data(int ik, float *x, float *y, int64_t n);
int     dc_get_data_2d(int ik, float *x, float *y, float *z, int64_t n,
                       int64_t *nx, int64_t *ny);

/* The crystal DISCUS holds. Atom types run 0..ntypes (0: vacancy, "VOID").
 * Ask for the sizes first, allocate, then fill (-1: a size does not match). */
void    dc_crystal_size(int64_t *natoms, int *ntypes);
void    dc_get_cell(double lattice[6],                /* a, b, c, alpha, beta, gamma */
                    char spcgr[DC_SPCGR_LEN], int64_t icc[3], int64_t *ncatoms);
int     dc_get_atoms(int64_t n, double *pos,          /* pos[n][3], fractional       */
                     int *type, int *prop, int *mole);
int     dc_get_atom_types(int ntypes, char *names,    /* names[ntypes+1][DC_NAME_LEN] */
                          double *biso, double *occ); /* [ntypes+1]; B in A^2       */
/* Replace the crystal, as "read stru" does for a file: every atom given
 * (the space group is recorded, not applied); types 1..ntypes; names
 * [ntypes][DC_NAME_LEN]; biso, occ [ntypes]; if has_anis, anis [ntypes][6]
 * = U11, U22, U33, U23, U13, U12 in A^2 (CIF convention); pos [natoms][3]
 * fractional. Returns 0, or -1 with an error for dc_last_error.            */
int     dc_set_crystal(const double lattice[6], const char *spcgr, int64_t nsp,
                       const int64_t icc[3], int64_t ncatoms,
                       int ntypes, const char *names, const double *biso, const double *occ,
                       int has_anis, const double *anis,
                       int64_t natoms, const double *pos, const int *type, const int *prop);

/* Replace the crystal, as "read cell" does for a file: the sites of an
 * asymmetric unit (pos [nsites][3] fractional, type 1..ntypes), expanded by
 * DISCUS's symmetry code for space group spcgr with origin choice 1 or 2
 * and setting[3] ("abc", ...; orthorhombic only), into icc unit cells;
 * types as for dc_set_crystal. tolerance: radius (A) below which two atoms
 * count as identical (an error). occupancy: 0 clear (all 1), 1 apply
 * (random vacancies), -1 keep. Returns 0, or -1 with an error.             */
int     dc_set_cell(const double lattice[6], const char *spcgr, int64_t nsp,
                    int origin, const char setting[3], const int64_t icc[3],
                    int ntypes, const char *names, const double *biso, const double *occ,
                    int has_anis, const double *anis,
                    int64_t nsites, const double *pos, const int *type,
                    double tolerance, int occupancy);
/* Per atom, the space-group operation (1-based; 1: the site itself) that
 * made it from its site.                                                     */
int     dc_get_atom_symmetry(int64_t n, int *isym);

/* Displacement parameters. Per type as given (anis [ntypes+1][6]); the
 * distinct tensors DISCUS made with the symmetry (uij [nanis][6], principal
 * axes prin [nanis][3][4]: unit vector, then <u^2>), and per atom the
 * tensor (1..nanis).                                                        */
int     dc_get_type_anis(int ntypes, double *anis);
int64_t dc_adp_count(void);
int     dc_get_adps(int64_t nanis, double *uij, double *prin);
int     dc_get_atom_adps(int64_t n, int *adp);

/* Molecules: per molecule type, character (0 atoms, 1 cube, 2 cylinder, 3
 * sphere, 4 edge, < 0 domains) and length; atoms [natoms]: the atoms
 * (1-based) of all molecules, one molecule after the other.                */
void    dc_molecule_size(int64_t *nmole, int *ntypes, int64_t *natoms);
int     dc_get_molecules(int64_t nmole, int64_t natoms, int *type, int *character,
                         int *length, int *atoms);
int     dc_set_molecules(int64_t nmole, int64_t natoms, const int *type,
                         const int *length, const int *atoms);

/* Atom properties: per atom a set of bits (0 normal, 1 molecule, 2 domain,
 * 3 outside, 4 external surface, 5 internal surface, 6 ligand, 7 temp), as
 * dc_get_atoms returns them. dc_set_properties sets them for all n atoms;
 * only bits 2..7 may differ from what DISCUS has (else -1). An atom that
 * gains "external" gets its local surface normal, as the property menu's
 * "set external" does. dc_select_atoms: which atoms DISCUS's property
 * selection picks (mask[0]: bits that count, mask[1]: required values);
 * selected[n] = 1 or 0.                                                     */
int     dc_set_properties(int64_t n, const int *prop);
int     dc_select_atoms(const int mask[2], int64_t n, int *selected);

/* Atom types: dc_set_atom_types sets the type (0 = vacancy, 1 .. number of
 * types) of all n atoms, as "replace <index>,<atom>" and "remove" do: an
 * atom that becomes a vacancy loses the property normal, one that stops
 * being a vacancy gains it. An atom that changes to an isotropic type gets
 * that type's B as its displacement tensor. -1 for a wrong n or type
 * (nothing changed).                                                        */
int     dc_set_atom_types(int64_t n, const int *types);

/* Neighbours with DISCUS's own search (do_find_env, as chem env, blen,
 * bang and bval use it): dc_find_neighbours finds, for every atom i with
 * center[i] != 0, the atoms j with neighbour[j] != 0 at rmin <= d <= rmax
 * (quick != 0: DISCUS's quick search; periodic[3]: periodic boundaries
 * along a, b, c; property selections ignored; an atom is not its own
 * neighbour at distance 0). Returns the number of pairs, or -1 (error
 * recorded). dc_get_neighbours then copies them: i, j 1-based, d in A,
 * pos[n][3] the neighbour's fractional position with the periodic offset
 * (pos - position of i is the bond vector); n must be that number. Frees
 * the pairs; returns 0, or -1 for a wrong n.                               */
int64_t dc_find_neighbours(int64_t n, const int *center, const int *neighbour,
                           double rmin, double rmax, int quick, const int periodic[3]);
int     dc_get_neighbours(int64_t n, int64_t *i, int64_t *j, double *d, double *pos);

/* Space-group operations of the current crystal as DISCUS uses them (its
 * setting and order, centring included; 1 is the identity): mats[n][4][4],
 * augmented matrices acting on fractional (x, y, z, 1); n must be
 * dc_symmetry_count(). Returns 0, or -1 for a wrong n.
 * dc_site_symmetry: DISCUS's "wyckoff" for one position pos[3] (moved into
 * the first unit cell if first != 0): the operations that map it onto
 * itself, up to 48: mats[48][4][4] (with the lattice translation needed),
 * ops[48] their numbers (1-based), extra[48] 1 where a lattice translation
 * was needed; info[3] = multiplicity, operations in the group, point-group
 * number; point[8] the point-group symbol; fixed[3][16] the special
 * position as text. Returns the number of operations, or -1 (error
 * recorded).                                                               */
int     dc_symmetry_count(void);
int     dc_get_symmetry(int n, double *mats);
int     dc_site_symmetry(double pos[3], int first, double *mats, int *ops, int *extra,
                         int info[3], char point[8], char fixed[48]);

#ifdef __cplusplus
}
#endif

#endif /* DIFFUSE_CORE_H */
