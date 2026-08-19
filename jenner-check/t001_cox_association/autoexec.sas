/* cap input rows for the captured run */
options obs=100;

/* The original script uses an external LIBNAME (lib) pointing to the
   authors' own institutional data store, which is not part of this
   repository. Point it at WORK so the macro's lib.<dataset> reference
   resolves against the synthetic cohort built in script.sas. */
libname lib (work);
