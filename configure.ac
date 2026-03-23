dnl 
dnl Michele Martone <michele.martone@lrz.de>
dnl Antonio Ragagnin <antonio.ragagnin@lrz.de>
dnl
AC_PREREQ([2.54])
AC_INIT([OpenGadget3],[0.0],[])
dnl AC_COPYRIGHT([Copyright (c) 2018-2018,...])
dnl AM_INIT_AUTOMAKE
AC_PROG_CC
AC_ARG_ENABLE(libs-detect, AC_HELP_STRING([--enable-libs-detect], [Attempt detecting libraries.]), [
	AC_MSG_NOTICE([Overriding CPPFLAGS and LDFLAGS])
	CPPFLAGS="$CPPFLAGS $GSL_INC $FFTW_INC $HDF5_INC"
	LDFLAGS="$LDFLAGS -L$GSL_LIBDIR -L$FFTW_LIBDIR -L$HDF5_BASE/lib"
	# LIBS="$LIBS $GSL_LIB $FFTW_LIB $HDF5_LIB"
])

rewritten_Config_sh=no
AC_ARG_ENABLE(default-config, AC_HELP_STRING([--enable-default-config], [Will set (overwriting) default Config.sh.]), [
	AC_MSG_NOTICE([Setting default Config.sh from Template-Config.sh])
	cp -v tests/FreefallCollapse/FREEFALL-SPH.Config.sh  Config.sh 
	rewritten_Config_sh=yes
	sed -i 's/#FFTW3\>/FFTW3/g' Config.sh 
	sed -i 's/#NOTYPEPREFIX_FFTW\>/NOTYPEPREFIX_FFTW/g' Config.sh 
	sed -i 's/#PM_FROM_L3\>/PM_FROM_L3/g' Config.sh 
])
AC_CHECK_HEADERS([gsl/gsl_sort.h], [break], AC_MSG_WARN([[GSL headers not found.]]))
AC_CHECK_HEADERS([hdf5.h], [break], AC_MSG_WARN([[HDF5 headers not found.]]))
AC_CHECK_HEADERS([fftw3-mpi.h], [break], AC_MSG_WARN([[FFTW3 headers not found.]]))
AC_CHECK_HEADERS([rfftw_mpi.h], [break], AC_MSG_WARN([[FFTW2 headers not found.]]))
AC_CHECK_HEADERS([drfftw_mpi.h], [break], AC_MSG_WARN([[FFTW2 headers not found.]]))
AC_CHECK_HEADERS([srfftw_mpi.h], [break], AC_MSG_WARN([[FFTW2 headers not found.]]))
AC_CHECK_LIB([hdf5],[H5Dread],true,false,[])
AC_CHECK_LIB([gsl],[gsl_interp_init],true,false,[-lgslcblas])
AC_CHECK_LIB([fftw3],[fftw_pickdim],true,false,[])
AC_CHECK_LIB([fftw3_mpi],[fftw_pickdim],true,false,[])
AC_CHECK_LIB([fftw3f],[fftw_pickdim],true,false,[])
AC_CHECK_PROG([HAVE_PERL],[perl],[yes],[no])
dnl
if test "${ac_cv_prog_HAVE_PERL}" = no ;then
                	AC_MSG_ERROR([PERL executable not found !])
fi
if test "${ac_cv_header_gsl_gsl_sort_h}" = no ;then
                	AC_MSG_WARN([GSL header missing!])
fi
AC_PROG_CXX
AC_OPENMP
AC_MSG_NOTICE([
	Detected:

	CC: ${CC}
	CXX: ${CXX}
	CPPFLAGS: ${CPPFLAGS}
	CFLAGS: ${CFLAGS}
	CXXFLAGS: ${CXXFLAGS}

	GSL header: ${ac_cv_header_gsl_gsl_sort_h}
	HDF5 header: ${ac_cv_header_hdf5_h}
	fftw3-mpi.h  header: ${ac_cv_header_fftw3_mpi_h}
	rfftw_mpi.h  header: ${ac_cv_header_rfftw_mpi_h}
	srfftw_mpi.h header: ${ac_cv_header_srfftw_mpi_h}
	drfftw_mpi.h header: ${ac_cv_header_drfftw_mpi_h}

	FFTW3 lib: ${ac_cv_lib_fftw3_fftw_pickdim}
	FFTW3-MPI lib: ${ac_cv_lib_fftw3_mpi_fftw_pickdim}
	FFTW3F lib: ${ac_cv_lib_fftw3f_fftw_pickdim}

	LDFLAGS: ${LDFLAGS}
	LIBS: ${LIBS}
	
	Generated Config.sh: ${rewritten_Config_sh}

dnl	GSL lib: ${ac_cv_header_gsl_gsl_sort_h}
dnl		HDF5 lib: ${ac_cv_header_hdf5_h}
dnl		FFTW3 lib: ${ac_cv_header_fftw3_h}
dnl	
	OpenMP flag: ${ac_cv_prog_c_openmp}
	
])
AC_OUTPUT([Makefile.conf])
dnl vim:syntax=config:number:
