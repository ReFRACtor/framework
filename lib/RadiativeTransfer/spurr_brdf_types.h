#ifndef SPURR_BRDF_TYPES_H
#define SPURR_BRDF_TYPES_H

namespace FullPhysics {

    /// These match numbers used internal to the Fortran code for Spurr based RTs
    enum SpurrBrdfType : int {
        LAMBERTIAN  = 1,
        ROSSTHIN    = 2,
        ROSSTHICK   = 3,
        LISPARSE    = 4,
        LIDENSE     = 5,
        HAPKE       = 6,
        ROUJEAN     = 7,
        RAHMAN      = 8,
        COXMUNK     = 9,
        BREONSOIL   = 10,
        BREONVEG    = 11,
        BPDFNDVI    = 12,
        NEWCMGLINT  = 13,
        RTKHOTSPOT  = 14,
        MODFRESNEL  = 15,
        SNOWBRDF    = 16,
        EMISSIVITY  = 100, // Not a real index from LIDORT family, but
                           // included to meet interface
        ROSSLI      = 101, // Not a real index from the LIDORT family: Lambertian plus Ross-thick plus Li-sparse
                           // (the MODIS-type BRDF), included to meet interface
        ROSSLI_SCALED = 102, // Not a real index from the LIDORT family: Lambertian plus the scaled Ross-thick
                           // and Li-sparse kernels (the scaled RTLS model, sRTLS), included to meet interface
        // Kernel indices that LIDORT, VLIDORT and 2stream have for the scaled kernels (local additions)
        ROSSTHICK_SCALED = 20,
        LISPARSE_SCALED  = 21,
        UNKNOWN = -999     // Type that will trigger an error, if we
                           // have a ground type that doesn't map to
                           // the spurr BRDF
    };
 
}

#endif
