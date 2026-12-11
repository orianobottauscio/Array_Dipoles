#include "fintrf.h"
C======================================================================
#if 0
C     
C     ideal_dipole_effect_interface.F
C     .F file needs to be preprocessed to generate .for equivalent
C     
#endif
C     
C     dipole_effect_interface.f
C
C     This is a MEX-file for MATLAB.
C     Copyright 1984-2018 The MathWorks, Inc.

C    Variabili INPUT non modificate:
C                   Nvars,x_input,PM_AngleVar_type,
C                   PM_AngleVar_step,PM_posX,PM_posY,PM_posZ,
C                   cubo_dimU2_shim_ref,cubo_dimV2_shim_ref,cubo_dimW2_shim_ref,
C                   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
C                   Nmax,PM_presence_saved,variable_conf,
C                   Jresidua_magneti,MuR,ideal_dipole
C    Variabili OUTPUT modificate:
C          deviation
C
C     Call structure
C     [deviation] = dipole_effect_interface(Nvars,x_input,PM_AngleVar_type,
C                   PM_AngleVar_step,PM_posX,PM_posY,PM_posZ,
C                   cubo_dimU2_shim_ref,cubo_dimV2_shim_ref,cubo_dimW2_shim_ref,
C                   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
C                   Nmax,PM_presence_saved,
C                   variable_conf,Jresidua_magneti,MuR,ideal_dipole)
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
      mwPointer MuR_ptr
      mwPointer ideal_dipole_ptr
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
      mwPointer mrows22, ncols22   !MuR_ptr
      mwPointer mrows23, ncols23   !ideal_dipole_ptr
      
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
      mwSize size22
      mwSize size23

!     Arguments for computational routine:
      INTEGER(4) Nvars
      INTEGER(4) PM_AngleVar_type
      INTEGER(4) DevOpt
      INTEGER(4) Npoint
      INTEGER(4) Bcomponent
      INTEGER(4) Nmax
      INTEGER(4) variable_conf
      integer(4) ideal_dipole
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
      REAL(8) MuR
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
      mrows22=mxGetM(prhs(22))
      ncols22=mxGetN(prhs(22))
      mrows23=mxGetM(prhs(23))
      ncols23=mxGetN(prhs(23))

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
      MuR_ptr = mxGetDoubles(prhs(22))
      ideal_dipole_ptr = mxGetPr(prhs(23))
      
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
      size23 = mrows23*ncols23
      call mxCopyPtrToInteger4(ideal_dipole_ptr,ideal_dipole,size23)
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
      size22 = mrows22*ncols22
      call mxCopyPtrToReal8(MuR_ptr,MuR,size22)

C     Create matrix for the return argument.

      plhs(1) = mxCreateNumericMatrix(mrows1,ncols1,
     +          mxClassIDFromClassName('double'),0)
      y1_ptr = mxGetPr(plhs(1))

C     Call the computational subroutine.
      CALL dipole_effect(Nvars,x_input,
     +   PM_AngleVar_type,PM_AngleVar_step,
     +   PM_posX,PM_posY,PM_posZ,
     +   cubo_dimU2_shim_ref,
     +   cubo_dimV2_shim_ref,
     +   cubo_dimW2_shim_ref,
     +   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
     +   Nmax,PM_presence_saved,variable_conf,
     +   Jresidua_magneti,MuR,ideal_dipole,
     +   deviation)
      
C     Load the data into y_ptr, which is the output to MATLAB.
      call mxCopyReal8ToPtr(deviation,y1_ptr,size1)

      return
      end
      
      SUBROUTINE dipole_effect(Nvars,x_input,
     +   PM_AngleVar_type,PM_AngleVar_step,
     +   PM_posX,PM_posY,PM_posZ,
     +   cubo_dimU2_shim_ref,
     +   cubo_dimV2_shim_ref,
     +   cubo_dimW2_shim_ref,
     +   B5,DevOpt,Npoint,xp,yp,zp,Bcomponent,
     +   Nmax,PM_presence_saved,variable_conf,
     +   Jresidua_magneti,MuR,ideal_dipole,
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
      INTEGER(4) ideal_dipole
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
      REAL(8) MuR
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
      REAL(8) U2(3)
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
        
        IF(ideal_dipole==1) THEN
!--------Dipolo ideale---------------------------      
         DO nd=1,Ndipoli_tot
           emme_tot=Jresidua_magneti*cubo_dimU2(nd)*
     +                               cubo_dimV2(nd)*
     +                               cubo_dimW2(nd)
           emme(1)=emme_tot*cos(angle(nd)/180.D0*PI)
           emme(2)=emme_tot*sin(angle(nd)/180.D0*PI)
           emme(3)=0.d0
           DO np=1,Npoint
             erre(1)=xp(np)-xdip(nd)
             erre(2)=yp(np)-ydip(nd)
             erre(3)=zp(np)-zdip(nd)
             erremod=norm2(erre)
             prod=emme(1)*erre(1)+
     +            emme(2)*erre(2)+
     +            emme(3)*erre(3)
             Bx5(np)=Bx5(np)+
     +        (3.d0*erre(1)*(prod/(erremod**5))-emme(1)/
     +        (erremod**3))/(4.d0*PI)
             By5(np)=By5(np)+
     +        (3.d0*erre(2)*(prod/(erremod**5))-emme(2)/
     +        (erremod**3))/(4.d0*PI)
             Bz5(np)=Bz5(np)+
     +        (3.d0*erre(3)*(prod/(erremod**5))-emme(3)/
     +        (erremod**3))/(4.d0*PI)
           ENDDO
         ENDDO
        ELSE
!--------Dipolo con fattore di forma---------------------------      
         DO nd=1,Ndipoli_tot
           U2(1)=sin(angle(nd)/180.D0*PI)
           U2(2)=-cos(angle(nd)/180.D0*PI)
           U2(3)=0.D0
           CALL f_plus2_par(Npoint,Bx5,By5,Bz5,
     +         xdip(nd),ydip(nd),zdip(nd),U2,
     +         cubo_dimU2(nd),cubo_dimV2(nd),cubo_dimW2(nd),
     +         Jresidua_magneti,MuR,xp,yp,zp)
         ENDDO
        ENDIF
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
      
      
      deallocate(xdip)
      deallocate(ydip)
      deallocate(zdip)
      deallocate(angle)
      deallocate(cubo_dimU2)
      deallocate(cubo_dimV2)
      deallocate(cubo_dimW2)
      deallocate(PM_presence)
      deallocate(dir_mag_shim)
      deallocate(iii)
      if(allocated(Bx5)) deallocate(Bx5)
      if(allocated(By5)) deallocate(By5)
      if(allocated(Bz5)) deallocate(Bz5)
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
      
      
      SUBROUTINE f_plus2_par(Npoint,Bx5,By5,Bz5,
     +         xdip,ydip,zdip,U2,
     +         dimU,dimV,dimW,valore_Jr,MuR,xp,yp,zp)
!--------------------------------------------------------------------
! Dipole Plus parallelo (Hegel-Herbert)
!--------------------------------------------------------------------
      IMPLICIT NONE
      integer(4) Npoint
      real(8) Bx5(Npoint)
      real(8) By5(Npoint)
      real(8) Bz5(Npoint)
      REAL(8) xp(Npoint)
      REAL(8) yp(Npoint)
      REAL(8) zp(Npoint)
      real(8) xdip
      real(8) ydip
      real(8) zdip
      real(8) U2(3)
      real(8) dimU
      real(8) dimV
      real(8) dimW
      real(8) valore_Jr
      real(8) valore_J
      real(8) NsN
      real(8) MuR
      real(8) drif(3,3)
      integer(4) k
      integer(4) l
      integer(4) m
      real(8) phi
      real(8) the
      real(8) psi
      real(8) r(3,3)      
      real(8) rt(3,3)      
      real(8) PI

      real(8), allocatable :: Hu(:)
      real(8), allocatable :: Hv(:)
      real(8), allocatable :: Hw(:)
      real(8), allocatable :: Hx(:)
      real(8), allocatable :: Hy(:)
      real(8), allocatable :: Hz(:)
      
      real(8), allocatable :: uP(:)
      real(8), allocatable :: vP(:)
      real(8), allocatable :: wP(:)
      real(8), allocatable :: a(:)
      real(8), allocatable :: a1(:)
      real(8), allocatable :: a2(:)
      real(8), allocatable :: a3(:)
      real(8), allocatable :: b1(:)
      real(8), allocatable :: b2(:)

      PI=ACOS(-1.D0)

!  Sistema magnete rispetto a master
      drif(1,1)=xdip
      drif(1,2)=ydip
      drif(1,3)=zdip
      drif(2,1)=xdip
      drif(2,2)=ydip
      drif(2,3)=zdip+dimW/2.D0
      drif(3,1)=xdip+U2(1)
      drif(3,2)=ydip+U2(2)
      drif(3,3)=zdip
      
      call eultre(drif,phi,the,psi)
      call matrot(phi,the,psi,r)
      rt=transpose(r)   !matrice trasposta per trasformazione inversa

      allocate(uP(Npoint))
      allocate(vP(Npoint))
      allocate(wP(Npoint))
      
!coord. punto di calcolo nel sistema magnete
      call global_to_local_par(Npoint,xp,yp,zp,uP,vP,wP,drif,rt)

      allocate(a(Npoint))
      allocate(a1(Npoint))
      allocate(a2(Npoint))
      allocate(a3(Npoint))
      allocate(b1(Npoint))
      allocate(b2(Npoint))

!Componenti B in sistema locale
      allocate(Hu(Npoint))
      allocate(Hv(Npoint))
      allocate(Hw(Npoint))
      Hu=0.D0
      Hv=0.D0
      Hw=0.D0
      DO k=1,2
       DO l=1,2
        DO m=1,2
         a=sqrt((uP+(-1.0)**k*dimU/2.D0)**2+(vP+(-1.0)**l*dimV/2.D0)**2+
     +     (wP+(-1.0)**m*dimW/2.D0)**2)
         Hu=Hu+(-1.0)**(k+l+m)*log(wP+(-1.0)**m*dimW/2.D0+a)
         Hw=Hw+(-1.0)**(k+l+m)*log(uP+(-1.0)**k*dimU/2.D0+a)
         a1=vP+(-1.0)**l*dimV/2.D0
         a2=uP+(-1.0)**k*dimU/2.D0
         b1=abs(uP+(-1.0)**k*dimU/2.D0)*(wP+(-1)**m*dimW/2.D0)
         b2=abs(vP+(-1.0)**l*dimV/2.D0)*a
         a3=atan(b1/b2)
         Hv=Hv-(-1.0)**(k+l+m)*sign(1.d0,a1)*sign(1.d0,a2)*a3
        ENDDO
       ENDDO
      ENDDO

      NsN=(dimU*dimW)/(dimU*dimV+dimV*dimW+dimW*dimU)
      valore_J=valore_Jr/(1.D0+MuR*NsN)

      Hu=Hu*valore_J/(4.D0*PI)
      Hv=Hv*valore_J/(4.D0*PI)
      Hw=Hw*valore_J/(4.D0*PI)
      allocate(Hx(Npoint))
      allocate(Hy(Npoint))
      allocate(Hz(Npoint))

      call vector_local_to_global_par(Npoint,Hu,Hv,Hw,Hx,Hy,Hz,r)
      
      Bx5=Bx5+Hx
      By5=By5+Hy
      Bz5=Bz5+Hz
      
      deallocate(a)
      deallocate(a1)
      deallocate(a2)
      deallocate(a3)
      deallocate(b1)
      deallocate(b2)
      deallocate(Hu)
      deallocate(Hv)
      deallocate(Hw)
      deallocate(uP)
      deallocate(vP)
      deallocate(wP)
      deallocate(Hx)
      deallocate(Hy)
      deallocate(Hz)
      RETURN
      END


      subroutine global_to_local_par(Npoint,xp,yp,zp,uP,vP,wP,drif,r)
!===================================================================
!     Il Punto di coordinate (XP,YP,ZP) nel sistema master
!     viene trasformato nel punto di coordinate (XPL,YPL,ZPL)
!     del sistema locale definito da DRIF
!===================================================================      
      implicit none
      integer(4) Npoint
      real(8) xp(Npoint)
      real(8) yp(Npoint)
      real(8) zp(Npoint)
      real(8) uP(Npoint)
      real(8) vP(Npoint)
      real(8) wP(Npoint)
      real(8) drif(3,3)
      real(8) r(3,3)
      integer(4) np
      real(8), allocatable :: vaus1(:,:)
      real(8), allocatable :: vaus2(:,:)
      allocate(vaus1(3,Npoint))
      allocate(vaus2(3,Npoint))
      vaus1(1,1:Npoint)=xp(1:Npoint)-drif(1,1)
      vaus1(2,1:Npoint)=yp(1:Npoint)-drif(1,2)
      vaus1(3,1:Npoint)=zp(1:Npoint)-drif(1,3)
      do np=1,Npoint
        call prod_matrice_vettore(r,vaus1(:,np),vaus2(:,np))
      enddo
      uP(1:Npoint)=vaus2(1,1:Npoint)
      vP(1:Npoint)=vaus2(2,1:Npoint)
      wP(1:Npoint)=vaus2(3,1:Npoint)
      deallocate(vaus1)
      deallocate(vaus2)
      return
      end


      subroutine vector_local_to_global_par(Npoint,vxl,vyl,vzl,
     +                                      vx,vy,vz,r)
!===================================================================
!       Dato un vettore di componenti (VXL,VYL,VZL) definite
!       nel sistema locale individuato da DRIF viene trasformato nel
!       vettore di componenti (VX,VY,VZ) del sistema master
!===================================================================
      implicit none
      integer(4) Npoint
      real(8) r(3,3)
      real(8) vxl(Npoint)
      real(8) vyl(Npoint)
      real(8) vzl(Npoint)
      real(8) vx(Npoint)
      real(8) vy(Npoint)
      real(8) vz(Npoint)
      integer(4) np
      real(8), allocatable :: vaus1(:,:)
      real(8), allocatable :: vaus2(:,:)
      allocate(vaus1(3,Npoint))
      allocate(vaus2(3,Npoint))
      vaus1(1,1:Npoint)=vxl(1:Npoint)
      vaus1(2,1:Npoint)=vyl(1:Npoint)
      vaus1(3,1:Npoint)=vzl(1:Npoint)
      do np=1,Npoint
        call prod_matrice_vettore(r,vaus1(:,np),vaus2(:,np))
      enddo
      vx(1:Npoint)=vaus2(1,1:Npoint)
      vy(1:Npoint)=vaus2(2,1:Npoint)
      vz(1:Npoint)=vaus2(3,1:Npoint)
      deallocate(vaus1)
      deallocate(vaus2)
      return
      end
      
      subroutine prod_matrice_vettore(r,vaus1,vaus2)
      implicit none
      integer(4) i
      integer(4) j
      real(8) r(3,3)
      real(8) vaus1(3)
      real(8) vaus2(3)
      do i=1,3
        vaus2(i)=0.d0
        do j=1,3
            vaus2(i)=vaus2(i)+r(i,j)*vaus1(j)
        enddo
      enddo
      return
      end

      
      subroutine eultre(drif,phi,the,psi)
!===================================================================================
!     ROUTINE PER DETERMINARE GLI ANGOLI DI EULERO CORRISPONDENTI
!     AD UN SISTEMA DI RIFERIMENTO CARTESIANO DI
!     ORIGINE                   XO,YO,ZO
!     PUNTO SU ASSE ZETA        XZ,YZ,ZZ
!     PUNTO SU ASSE X           XX,YX,ZX
!
!     GLI ANGOLI SONO:
!
!     PHI ROTAZIONE ATTORNO ALL'ASSE Z DEL RIFERIMENTO PRINCIPALE
!     THE ROTAZIONE ATTORNO ALL'ASSE X DEL SISTEMA RUOTATO DI PHI
!     PSI ROTAZIONE ATTORNO ALL'ASSE Z DEL SISTEMA RUOTATO DI PHI E THE
!
!     NOTAZIONE GOLDSTEIN
!===================================================================================
      implicit none
      real(8) drif(3,3)
      real(8) ux(3)
      real(8) uz(3)
      real(8) an(3)
      real(8) phi
      real(8) the
      real(8) psi
      real(8) eta1
      real(8) ango
!     TRASLAZIONE NELL'ORIGINE
      uz=drif(2,1:3)-drif(1,1:3)
      ux=drif(3,1:3)-drif(1,1:3)
!     NORMALIZZAZIONE DEI VETTORI PZ E PX
      ux=ux/norm2(ux)
      uz=uz/norm2(uz)
!     CALCOLO ANGOLO PHI DALLA DIREZIONE DEL PRODOTTO VETTORE
      an(1)=-uz(2)
      an(2)=uz(1)
      an(3)=0.d0
      phi = atan2(an(2),an(1))
!     RICAVA THE DAL PRODOTTO SCALARE DI UZ E VERSORE ASSE Z
      eta1=-uz(1)*sin(phi)+uz(2)*cos(phi)
      if(eta1 <= 0.d0)then
          the=acos(uz(3))
      else
          the=-acos(uz(3));
      endif
!     RICAVA PSI DAL PRODOTTO SCALARE DI UX CON IL VERSORE DELL'ASSE X RUOTATO
      an(1)=cos(phi)
      an(2)=sin(phi)
      an(3)=0.d0
      eta1=ux(1)*(-cos(the)*sin(phi))+
     +     ux(2)*cos(the)*cos(phi)+
     +     ux(3)*sin(the)
      ango=dot_product(ux,an)
      if(eta1 >= 0.d0)then
          psi=acos(ango)
      else
          psi=-acos(ango)
      endif
      return
      end
      

      subroutine matrot(phi,the,psi,r)
!=========================================================================
!     ROUTINE CHE CALCOLA LA MATRICE DI ROTAZIONE DATI GLI ANGOLI
!     DI EULERO NOTAZIONE GOLDSTEIN
!     {X}=[R]{X'}
!=========================================================================
      implicit none
      real(8) phi
      real(8) the
      real(8) psi
      real(8) r(3,3)      
      r(1,1)=cos(psi)*cos(phi)-cos(the)*sin(phi)*sin(psi)
      r(1,2)=-sin(psi)*cos(phi)-cos(the)*sin(phi)*cos(psi)
      r(1,3)=sin(the)*sin(phi)
!
      r(2,1)=cos(psi)*sin(phi)+cos(the)*cos(phi)*sin(psi)
      r(2,2)=-sin(psi)*sin(phi)+cos(the)*cos(phi)*cos(psi)
      r(2,3)=-sin(the)*cos(phi)
!
      r(3,1)=sin(the)*sin(psi)
      r(3,2)=sin(the)*cos(psi)
      r(3,3)=cos(the)
      return
      end