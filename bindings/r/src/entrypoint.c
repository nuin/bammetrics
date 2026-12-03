// The R entry point: registers the routines of the Rust library.
#include <R_ext/Rdynload.h>

void R_init_bammetrics_extendr(DllInfo *dll);

void R_init_bammetrics(DllInfo *dll) { R_init_bammetrics_extendr(dll); }
