/* Prototypes for NASA's fold kernel compiled in its three modes (see nasa_*.c). */
#ifndef NASA_REF_H
#define NASA_REF_H
#define NASA_FOLD_ARGS double*, double*, int, double*, int, double, int, double, double, double, int, \
    double*, double*, double*, double*, double*, double*, int*, int*, double*, double*, double*, double*, double*
void nasa_fold_all(NASA_FOLD_ARGS);
void nasa_fold_phases(NASA_FOLD_ARGS);
void nasa_fold_one(NASA_FOLD_ARGS);
#endif
