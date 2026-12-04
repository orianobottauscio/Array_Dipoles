#include "fintrf.h"
C======================================================================
#if 0
C     
C     ideal_dipole_effect_interface.F
C     .F file needs to be preprocessed to generate .for equivalent
C     
#endif
C     
C     ideal_dipole_effect_interface.f
C
C     This is a MEX-file for MATLAB.
C     Copyright 1984-2018 The MathWorks, Inc.

C    Variabili INPUT non modificate:
C                   Nvars,x_input,PM_AngleVar_type,
C                   PM_AngleVar_step,PM_posX,PM_posY,PM_posZ,
C                   cubo_dimU2_shim_ref,cubo_dimV2_shim_ref,cubo_dimW2_shim_ref,
C                   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
C                   Nmax,PM_presence_saved,variable_conf,
C                   Jresidua_magneti
C    Variabili OUTPUT modificate:
C          deviation
C
C     Call structure
C     [deviation] = ideal_dipole_effect_interface(Nvars,x_input,PM_AngleVar_type,
C                   PM_AngleVar_step,PM_posX,PM_posY,PM_posZ,
C                   cubo_dimU2_shim_ref,cubo_dimV2_shim_ref,cubo_dimW2_shim_ref,
C                   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
C                   Nmax,PM_presence_saved,
C                   variable_conf,Jresidua_magneti)
C======================================================================                                
C     Gateway routine
      subroutine mexFunction(nlhs, plhs, nrhs, prhs)

C     Declarations
      implicit none

C     mexFunction arguments:
      mwPointer plhs(*), prhs(*)
      integer nlhs, nrhs

C     Function declarations:

      mwPointer mxGetDoubles
      mwPointer mxGetComplexDoubles
      mwPointer mxGetPr

      mwPointer mxCreateDoubleMatrix
      mwPointer mxCreateNumericMatrix
      mwPointer mxClassIDFromClassName

      integer mxIsNumeric
      mwPointer mxGetM, mxGetN

C     Pointers to input/output mxArrays:
      mwPointer Nvars_ptr
      mwPointer x_input_ptr
      mwPointer PM_AngleVar_type_ptr
      mwPointer PM_AngleVar_step_ptr
      mwPointer PM_posX_ptr
      mwPointer PM_posY_ptr
      mwPointer PM_posZ_ptr
      mwPointer cubo_dimU2_shim_ref_ptr
      mwPointer cubo_dimV2_shim_ref_ptr
      mwPointer cubo_dimW2_shim_ref_ptr
      mwPointer B5_ptr
      mwPointer DevOpt_ptr
      mwPointer Npoint_ptr
      mwPointer xp_ptr
      mwPointer yp_ptr
      mwPointer zp_ptr
      mwPointer Bcomponent_ptr
      mwPointer Nmax_ptr
      mwPointer PM_presence_saved_ptr
      mwPointer variable_conf_ptr
      mwPointer Jresidua_magneti_ptr
      mwPointer y1_ptr

C     Array information:
      mwPointer mrows1, ncols1   !Nvars_ptr
      mwPointer mrows2, ncols2   !x_input_ptr
      mwPointer mrows3, ncols3   !PM_AngleVar_type_ptr
      mwPointer mrows4, ncols4   !PM_AngleVar_step_ptr
      mwPointer mrows5, ncols5   !PM_posX_ptr
      mwPointer mrows8, ncols8   !cubo_dimU2_shim_ref_ptr
      mwPointer mrows11, ncols11   !B5_ptr
      mwPointer mrows12, ncols12   !DevOpt_ptr
      mwPointer mrows13, ncols13   !Npoint_ptr
      mwPointer mrows14, ncols14   !xp_ptr
      mwPointer mrows17, ncols17   !Bcomponent_ptr
      mwPointer mrows18, ncols18   !Nmax_ptr
      mwPointer mrows19, ncols19   !PM_presence_saved_ptr
      mwPointer mrows20, ncols20   !variable_conf_ptr
      mwPointer mrows21, ncols21   !Jresidua_magneti_ptr
      
      mwSize size1
      mwSize size2
      mwSize size3
      mwSize size4
      mwSize size5
      mwSize size8
      mwSize size11
      mwSize size12
      mwSize size13
      mwSize size14
      mwSize size17
      mwSize size18
      mwSize size19
      mwSize size20
      mwSize size21

C     Arguments for computational routine:
      INTEGER(4) Nvars
      INTEGER(4) PM_AngleVar_type
      INTEGER(4) DevOpt
      INTEGER(4) Npoint
      INTEGER(4) Bcomponent
      INTEGER(4) Nmax
      INTEGER(4) variable_conf
      INTEGER(4), allocatable ::  PM_presence_saved(:)
      REAL(8) PM_AngleVar_step
      REAL(8) cubo_dimU2_shim_ref
      REAL(8) cubo_dimV2_shim_ref
      REAL(8) cubo_dimW2_shim_ref
      REAL(8), allocatable ::  x_input(:)
      REAL(8), allocatable ::  PM_posX(:)
      REAL(8), allocatable ::  PM_posY(:)
      REAL(8), allocatable ::  PM_posZ(:)
      REAL(8), allocatable ::  B5(:)
      REAL(8), allocatable ::  xp(:)
      REAL(8), allocatable ::  yp(:)
      REAL(8), allocatable ::  zp(:)
      
      REAL(8) Jresidua_magneti
      REAL(8) deviation
      
C     Validate inputs

C     Get the size of the input array.

      mrows1=mxGetM(prhs(1))
      ncols1=mxGetN(prhs(1))
      mrows2=mxGetM(prhs(2))
      ncols2=mxGetN(prhs(2))
      mrows3=mxGetM(prhs(3))
      ncols3=mxGetN(prhs(3))
      mrows4=mxGetM(prhs(4))
      ncols4=mxGetN(prhs(4))
      mrows5=mxGetM(prhs(5))
      ncols5=mxGetN(prhs(5))
      mrows8=mxGetM(prhs(8))
      ncols8=mxGetN(prhs(8))
      mrows11=mxGetM(prhs(11))
      ncols11=mxGetN(prhs(11))
      mrows12=mxGetM(prhs(12))
      ncols12=mxGetN(prhs(12))
      mrows13=mxGetM(prhs(13))
      ncols13=mxGetN(prhs(13))
      mrows14=mxGetM(prhs(14))
      ncols14=mxGetN(prhs(14))
      mrows17=mxGetM(prhs(17))
      ncols17=mxGetN(prhs(17))
      mrows18=mxGetM(prhs(18))
      ncols18=mxGetN(prhs(18))
      mrows19=mxGetM(prhs(19))
      ncols19=mxGetN(prhs(19))
      mrows20=mxGetM(prhs(20))
      ncols20=mxGetN(prhs(20))
      mrows21=mxGetM(prhs(21))
      ncols21=mxGetN(prhs(21))

C     Create Fortran array from the input argument.

      Nvars_ptr = mxGetPr(prhs(1))
      x_input_ptr = mxGetDoubles(prhs(2))
      PM_AngleVar_type_ptr = mxGetPr(prhs(3))
      PM_AngleVar_step_ptr = mxGetDoubles(prhs(4))
      PM_posX_ptr = mxGetDoubles(prhs(5))
      PM_posY_ptr = mxGetDoubles(prhs(6))
      PM_posZ_ptr = mxGetDoubles(prhs(7))
      cubo_dimU2_shim_ref_ptr = mxGetDoubles(prhs(8))
      cubo_dimV2_shim_ref_ptr = mxGetDoubles(prhs(9))
      cubo_dimW2_shim_ref_ptr = mxGetDoubles(prhs(10))
      B5_ptr = mxGetDoubles(prhs(11))
      DevOpt_ptr = mxGetPr(prhs(12))
      Npoint_ptr = mxGetPr(prhs(13))
      xp_ptr = mxGetDoubles(prhs(14))
      yp_ptr = mxGetDoubles(prhs(15))
      zp_ptr = mxGetDoubles(prhs(16))
      Bcomponent_ptr = mxGetPr(prhs(17))
      Nmax_ptr = mxGetPr(prhs(18))
      PM_presence_saved_ptr = mxGetPr(prhs(19))
      variable_conf_ptr = mxGetPr(prhs(20))
      Jresidua_magneti_ptr = mxGetDoubles(prhs(21))
      
      size1 = mrows1*ncols1
      call mxCopyPtrToInteger4(Nvars_ptr,Nvars,size1)
      size3 = mrows3*ncols3
      call mxCopyPtrToInteger4(PM_AngleVar_type_ptr,
     +                         PM_AngleVar_type,size3)
      size12 = mrows12*ncols12
      call mxCopyPtrToInteger4(DevOpt_ptr,DevOpt,size12)
      size13 = mrows13*ncols13
      call mxCopyPtrToInteger4(Npoint_ptr,Npoint,size13)
      size17 = mrows17*ncols17
      call mxCopyPtrToInteger4(Bcomponent_ptr,Bcomponent,size17)
      size18 = mrows18*ncols18
      call mxCopyPtrToInteger4(Nmax_ptr,Nmax,size18)
      size19 = mrows19*ncols19
      allocate(PM_presence_saved(Nmax))
      call mxCopyPtrToInteger4(PM_presence_saved_ptr,
     +     PM_presence_saved,size19)
      size20 = mrows20*ncols20
      call mxCopyPtrToInteger4(variable_conf_ptr,variable_conf,size20)
!
      size2 = mrows2*ncols2
      allocate(x_input(Nvars))
      call mxCopyPtrToReal8(x_input_ptr,x_input,size2)
      size4 = mrows4*ncols4
      call mxCopyPtrToReal8(PM_AngleVar_step_ptr,
     +     PM_AngleVar_step,size4)
      size5 = mrows5*ncols5
      allocate(PM_posX(Nmax))
      call mxCopyPtrToReal8(PM_posX_ptr,PM_posX,size5)
      allocate(PM_posY(Nmax))
      call mxCopyPtrToReal8(PM_posY_ptr,PM_posY,size5)
      allocate(PM_posZ(Nmax))
      call mxCopyPtrToReal8(PM_posZ_ptr,PM_posZ,size5)
      size8 = mrows8*ncols8
      call mxCopyPtrToReal8(cubo_dimU2_shim_ref_ptr,
     +   cubo_dimU2_shim_ref,size8)
      call mxCopyPtrToReal8(cubo_dimV2_shim_ref_ptr,
     +   cubo_dimV2_shim_ref,size8)
      call mxCopyPtrToReal8(cubo_dimW2_shim_ref_ptr,
     +   cubo_dimW2_shim_ref,size8)
      size11 = mrows11*ncols11
      allocate(B5(Npoint))
      call mxCopyPtrToReal8(B5_ptr,B5,size11)
      size14 = mrows14*ncols14
      allocate(xp(Npoint))
      call mxCopyPtrToReal8(xp_ptr,xp,size14)
      allocate(yp(Npoint))
      call mxCopyPtrToReal8(yp_ptr,yp,size14)
      allocate(zp(Npoint))
      call mxCopyPtrToReal8(zp_ptr,zp,size14)
      size21 = mrows21*ncols21
      call mxCopyPtrToReal8(Jresidua_magneti_ptr,
     +    Jresidua_magneti,size21)

C     Create matrix for the return argument.

      plhs(1) = mxCreateNumericMatrix(mrows1,ncols1,
     +          mxClassIDFromClassName('double'),0)
      y1_ptr = mxGetPr(plhs(1))

C     Call the computational subroutine.
      CALL ideal_dipole_effect(Nvars,x_input,
     +   PM_AngleVar_type,PM_AngleVar_step,
     +   PM_posX,PM_posY,PM_posZ,
     +   cubo_dimU2_shim_ref,
     +   cubo_dimV2_shim_ref,
     +   cubo_dimW2_shim_ref,
     +   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
     +   Nmax,PM_presence_saved,variable_conf,
     +   Jresidua_magneti,
     +   deviation)
      
C     Load the data into y_ptr, which is the output to MATLAB.
      call mxCopyReal8ToPtr(deviation,y1_ptr,size1)

      return
      end
      
      SUBROUTINE ideal_dipole_effect(Nvars,x_input,
     +   PM_AngleVar_type,PM_AngleVar_step,
     +   PM_posX,PM_posY,PM_posZ,
     +   cubo_dimU2_shim_ref,
     +   cubo_dimV2_shim_ref,
     +   cubo_dimW2_shim_ref,
     +   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
     +   Nmax,PM_presence_saved,variable_conf,
     +   Jresidua_magneti,
     +   deviation)
      use, intrinsic :: iso_fortran_env
      use, intrinsic :: ieee_arithmetic

      IMPLICIT NONE

      INTEGER(4) Nvars
      INTEGER(4) PM_AngleVar_type
      INTEGER(4) DevOpt
      INTEGER(4) Npoint
      INTEGER(4) Bcomponent
      INTEGER(4) Nmax
      INTEGER(4) PM_presence_saved(Nmax)
      INTEGER(4) variable_conf
      REAL(8) PM_AngleVar_step
      REAL(8) cubo_dimU2_shim_ref
      REAL(8) cubo_dimV2_shim_ref
      REAL(8) cubo_dimW2_shim_ref
      REAL(8) x_input(Nvars)
      REAL(8) PM_posX(Nmax)
      REAL(8) PM_posY(Nmax)
      REAL(8) PM_posZ(Nmax)
      REAL(8) B5(Npoint)
      REAL(8) xp(Npoint)
      REAL(8) yp(Npoint)
      REAL(8) zp(Npoint)
      REAL(8) Jresidua_magneti
      REAL(8) deviation
!    Interne
      INTEGER(4), allocatable :: PM_presence(:)
      REAL(8), allocatable :: dir_mag_shim(:)
      LOGICAL, allocatable ::  iii(:)
      INTEGER(4) ii
      INTEGER(4) nd
      INTEGER(4) np
      INTEGER(4) Ndipoli_tot
      REAL(8), allocatable :: xdip(:)
      REAL(8), allocatable :: ydip(:)
      REAL(8), allocatable :: zdip(:)
      REAL(8), allocatable :: angle(:)
      REAL(8), allocatable :: cubo_dimU2(:)
      REAL(8), allocatable :: cubo_dimV2(:)
      REAL(8), allocatable :: cubo_dimW2(:)
      REAL(8), allocatable :: Bx5(:)
      REAL(8), allocatable :: By5(:)
      REAL(8), allocatable :: Bz5(:)
      REAL(8) emme(3)
      REAL(8) erre(3)
      REAL(8) emme_tot
      REAL(8) PI
      REAL(8) prod
      REAL(8) erremod
      REAL(8) nan_value
      
!
      allocate(PM_presence(Nmax))
      allocate(dir_mag_shim(Nmax))
      allocate(iii(Nmax))
!      
      PM_presence=PM_presence_saved
      nan_value = ieee_value(nan_value, ieee_quiet_nan)
!
      iii=PM_presence.GT.0      
      IF(PM_AngleVar_type==1)THEN    !Variazione continua
        dir_mag_shim=UNPACK(x_input,iii,nan_value)
      ELSEIF(PM_AngleVar_type==2)THEN    !Variazione discreta
        dir_mag_shim=(UNPACK(x_input,iii,nan_value)-1)*PM_AngleVar_step
      ENDIF
      IF(variable_conf==1)THEN
        where (dir_mag_shim.GT.360) PM_presence = 0
      ENDIF
!      
      allocate(xdip(Nmax))
      allocate(ydip(Nmax))
      allocate(zdip(Nmax))
      allocate(angle(Nmax))
      allocate(cubo_dimU2(Nmax))
      allocate(cubo_dimV2(Nmax))
      allocate(cubo_dimW2(Nmax))
      Ndipoli_tot=0
!
      DO ii=1,Nmax
        IF(PM_presence(ii).GT.0)THEN
          Ndipoli_tot=Ndipoli_tot+1
          xdip(Ndipoli_tot)=PM_posX(ii)
          ydip(Ndipoli_tot)=PM_posY(ii)
          zdip(Ndipoli_tot)=PM_posZ(ii)
          angle(Ndipoli_tot)=dir_mag_shim(ii)
          cubo_dimU2(Ndipoli_tot)=cubo_dimU2_shim_ref
          cubo_dimV2(Ndipoli_tot)=cubo_dimV2_shim_ref
          cubo_dimW2(Ndipoli_tot)=cubo_dimW2_shim_ref
        ENDIF
      ENDDO
!
      IF(Ndipoli_tot.GT.0)THEN
        PI=ACOS(-1.D0)
        allocate(Bx5(Npoint))
        allocate(By5(Npoint))
        allocate(Bz5(Npoint))
        Bx5=0.d0
        By5=0.d0
        Bz5=0.d0
        DO nd=1,Ndipoli_tot
          emme_tot=Jresidua_magneti*cubo_dimU2(nd)*
     +                              cubo_dimV2(nd)*
     +                              cubo_dimW2(nd)
          emme(1)=emme_tot*cos(angle(nd)/180.D0*PI)
          emme(2)=emme_tot*sin(angle(nd)/180.D0*PI)
          emme(3)=0.d0
          DO np=1,Npoint
            erre(1)=xp(np)-xdip(nd)
            erre(2)=yp(np)-ydip(nd)
            erre(3)=zp(np)-zdip(nd)
            erremod=norm2(erre)
            prod=emme(1)*erre(1)+
     +           emme(2)*erre(2)+
     +           emme(3)*erre(3)
            Bx5(np)=Bx5(np)+
     +       (3.d0*erre(1)*(prod/(erremod**5))-emme(1)/
     +       (erremod**3))/(4.d0*PI)
            By5(np)=By5(np)+
     +       (3.d0*erre(2)*(prod/(erremod**5))-emme(2)/
     +       (erremod**3))/(4.d0*PI)
            Bz5(np)=Bz5(np)+
     +       (3.d0*erre(3)*(prod/(erremod**5))-emme(3)/
     +       (erremod**3))/(4.d0*PI)
          ENDDO
        ENDDO
        IF(Bcomponent==1)THEN
         B5=B5+Bx5
        ELSEIF(Bcomponent==2)THEN
         B5=B5+By5
        ELSEIF(Bcomponent==3)THEN
         B5=B5+Bz5
        ELSE
         B5=B5+sqrt(Bx5**2+By5**2+Bz5**2)
        ENDIF
      ENDIF
      IF(DevOpt==1)THEN   !Dev1
        call variability1(Npoint,B5,deviation)
      ELSEIF(DevOpt==2)THEN   !Dev2
        call variability2(Npoint,B5,deviation)
      ELSEIF(DevOpt==3)THEN   !Dev3
        call variability3(Npoint,B5,deviation)
      ELSEIF(DevOpt==4)THEN   !dB
        call variability_delta(Npoint,B5,deviation)
      ENDIF
      RETURN
      END
      
      subroutine variability_delta(Npoint,B5,dB_uT)
      IMPLICIT NONE
      INTEGER(4) Npoint
      REAL(8) B5(Npoint)
      REAL(8) dB_uT
      REAL(8) Bmin
      REAL(8) Bmax
      Bmin=minval(abs(B5))
      Bmax=maxval(abs(B5))
      dB_uT=(Bmax-Bmin)*1e6
      return
      end
      
      subroutine variability1(Npoint,B5,DEV1_ppm)
      IMPLICIT NONE
      INTEGER(4) Npoint
      REAL(8) B5(Npoint)
      REAL(8) DEV1_ppm
      REAL(8) Bmin
      REAL(8) Bmax
      REAL(8) Bmean
      Bmin=minval(abs(B5))
      Bmax=maxval(abs(B5))
      Bmean=sum(abs(B5))/Npoint
      DEV1_ppm=(Bmax-Bmin)/Bmean*1e6
      return
      end
      
      subroutine variability2(Npoint,B5,DEV2_ppm)
      IMPLICIT NONE
      INTEGER(4) Npoint
      REAL(8) B5(Npoint)
      REAL(8) DEV2_ppm
      REAL(8) Bstd
      REAL(8) Bmean
      Bmean=sum(abs(B5))/Npoint
      Bstd=sqrt(sum((B5 - Bmean)**2) / (Npoint - 1))
      DEV2_ppm=Bstd/Bmean*1e6
      return
      end
      
      subroutine variability3(Npoint,B5,DEV3_ppm)
      IMPLICIT NONE
      INTEGER(4) Npoint
      REAL(8) B5(Npoint)
      REAL(8) DEV3_ppm
      REAL(8) Bmin
      REAL(8) Bmax
      REAL(8) B0
      Bmin=minval(abs(B5))
      Bmax=maxval(abs(B5))
      B0=abs(B5(Npoint))
      DEV3_ppm=(Bmax-Bmin)/B0*1e6
      return
      end