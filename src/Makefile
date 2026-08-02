F90?=ifx
MPI?=impi

help:
	@echo "----------------------------------------------------------------------------"
	@echo "Usage: make F90=<f90> {configure,compute,all}"
	@echo ""
	@echo "Example: 'make all' will create all the EUC executable files in ../bin"
	@echo ""
	@echo "Other possible options:"
	@echo "--- <f90> is your own Fortran90 compiler (possible choices: ifx, gfortran). Default is ifx"
	@echo ""
	@echo "REMARK: -EUC_bands must be linked with the FEAST eigenvalue library: www.feast-solver.org"
	@echo "          -FEAST must be compiled with the same <f90> and <mpi> options."
	@echo "        -EUC_bands also needs the Tetgen/Triangle library (GNU-GPL License): 
	@echo "          Tetgen: 'wias-berlin.de/software/tetgen' ; Triangle: 'www.cs.cmu.edu/~quake/triangle.html"
	@echo "          -install the executable tetgen/triangle in your PATH or copy it in the /bin EUC_bands directory."
	@echo "----------------------------------------------------------------------------"


NAME_preprocessing = euc_preprocessing
NAME_postprocessing = euc_postprocessing


preprocessing: $(NAME_preprocessing)
postprocessing: $(NAME_postprocessing)

all: preprocessing postprocessing clean



# intel fortran
ifeq ($(F90),ifx)
F90FLAGS= -O3 -qopenmp 
#F90FLAGS += -g -traceback -check all -check bounds -check uninit -ftrapuv -debug all -gen-interfaces  #-heap-arrays 1
endif

### intel mpi
ifeq ($(MPI),impi)
PF90=mpiifort -f90=$(F90)
PF90FLAGS= $(F90FLAGS) 
endif


# intel fortran
ifeq ($(F90),ifx)
LIB1 = -qmkl=parallel -lmkl_blacs_intelmpi_lp64  -liomp5 -lpthread -lm -ldl
endif


## uses intel ifort compiler
#COMPILER = gfortran #ifx
#TARGET = gw_compute

#OBJS_preprocessing = class_linkedlist.o tools.o basisfunctions.o preprocessing_x.o euc_preprocessing.o
#OBJS_postprocessing = class_linkedlist.o tools.o basisfunctions.o preprocessing_x.o postprocessing_x.o euc_postprocessing.o



## for FEAST
LIB2 = -L${FEASTROOT}/lib/x64 -lpfeast

#### intel mpi
#ifeq ($(MPI),impi)
#PF90=mpiifort -f90=$(F90)
#PF90FLAGS1= $(F90FLAGS1) 
#PF90FLAGS2= $(F90FLAGS2) 
#PF90FLAGS3= $(F90FLAGS3) 
#PF90FLAGS4= $(F90FLAGS4) 
#endif

# intel fortran
ifeq ($(F90),ifx)
## intel MKL
F90FLAGS2 = -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_intel_thread.a ${MKLROOT}/lib/intel64/libmkl_core.a -Wl,--end-group -liomp5 -lpthread -lm -ldl -I"${MKLROOT}/include"
#F90FLAGS2 += -O3 -qopenmp
## Libxc
F90FLAGS3 = -I${includedir} -O3 -qopenmp
F90FLAGS4 = -L${libdir} -lxcf90 -lxc
#F90FLAGS2 += -g -traceback -check all -check bounds -check uninit -ftrapuv -debug all -gen-interfaces  #-heap-arrays 1
endif

# gnu fortran
ifeq ($(F90),gfortran)
## intel MKL
F90FLAGS2 = -m64  -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_gf_lp64.a ${MKLROOT}/lib/intel64/libmkl_gnu_thread.a ${MKLROOT}/lib/intel64/libmkl_core.a -Wl,--end-group -lgomp -lpthread -lm -ldl -m64  -I"${MKLROOT}/include" -fallow-argument-mismatch
#F90FLAGS2 += -O3 -fopenmp
## Libxc
F90FLAGS3 = -I${includedir2} -fallow-argument-mismatch
F90FLAGS4 = -L${libdir2} -lxcf90 -lxc
endif




## for intel MKL
#F90FLAGS2 = -Wl,--start-group ${MKLROOT}/lib/intel64/libmkl_intel_lp64.a ${MKLROOT}/lib/intel64/libmkl_intel_thread.a ${MKLROOT}/lib/intel64/libmkl_core.a -Wl,--end-group -liomp5 -lpthread -lm -ldl -I"${MKLROOT}/include"
#F90FLAGS2 = -O3 -fopenmp -m64  -Wl,--start-group ${MKLROOT}/lib/libmkl_gf_lp64.a ${MKLROOT}/lib/libmkl_gnu_thread.a ${MKLROOT}/lib/libmkl_core.a -Wl,--end-group -lgomp -lpthread -lm -ldl -m64  -I"${MKLROOT}/include"
#F90FLAGS2 += -g -traceback -check all -check bounds -check uninit -ftrapuv -debug all -gen-interfaces  #-heap-arrays 1
## for Libxc
#F90FLAGS3 = -I${includedir}
#F90FLAGS4 = -L${libdir} -lxcf90 -lxc

#$(F90) -g -O0 -fcheck=all -o $(TARGET) $(OBJS) $(F90FLAGS1) $(F90FLAGS2) $(F90FLAGS4)
#$(F90) -g -O0 -fcheck=all -c $< -o $@ $(F90FLAGS3)

#$(F90) -g -O1 -fsanitize=address -o $(TARGET) $(OBJS) $(F90FLAGS1) $(F90FLAGS2) $(F90FLAGS4)
#$(F90) -g -O1 -fsanitize=address -fno-omit-frame-pointer -c $< -o $@ $(F90FLAGS3)

#all = $(TARGET)



CODE90_preprocessing = class_linkedlist.f90 tools.f90 basisfunctions.f90 preprocessing_x.f90 euc_preprocessing.f90
CODE90_postprocessing = class_linkedlist.f90 tools.f90 basisfunctions.f90 preprocessing_x.f90 postprocessing_x.f90 euc_postprocessing.f90

###################################
#### OBJECTS CODE FILES
###################################

OBJS_preprocessing =  $(CODE90_preprocessing:.f90=.o)
OBJS_postprocessing =  $(CODE90_postprocessing:.f90=p.o)
#############

# .SUFFIXES:
.SUFFIXES: .f90 .o
.PHONY: clean all

%.o: %.f90
	$(F90) -c $< -o $@

%p.o: %.f90
	$(PF90) -c $< -o $@ $(PF90FLAGS) $(LIB1)

#$(NAME_preprocessing) : $(OBJS_preprocessing)
#	$(F90) -o $(NAME_preprocessing) $(OBJS_preprocessing) $(F90FLAGS1) $(F90FLAGS2) $(F90FLAGS4)
#	mv $(NAME_preprocessing) ../bin

#$(NAME_postprocessing) : $(OBJS_postprocessing)
#	$(F90) -o $(NAME_postprocessing) $(OBJS_postprocessing) $(F90FLAGS1) $(F90FLAGS2) $(F90FLAGS4)
#	mv $(NAME_postprocessing) ../bin

$(NAME_preprocessing) : $(OBJS_preprocessing)
	$(F90) $(F90FLAGS) $(OBJS_preprocessing) $(F90FLAGS2) -o $(NAME_preprocessing)
	mv $(NAME_preprocessing) ../bin

$(NAME_postprocessing) : $(OBJS_postprocessing)
	$(PF90) $(PF90FLAGS) $(OBJS_postprocessing) $(LIB2) $(LIB1) -o $(NAME_postprocessing)
	mv $(NAME_postprocessing) ../bin
	


clean:
	-@rm  *.o *.mod
#	rm -f *.o *.mod $(TARGET)


