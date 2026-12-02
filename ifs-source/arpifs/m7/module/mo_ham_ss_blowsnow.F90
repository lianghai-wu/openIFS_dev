! (C) Copyright 2026- ECMWF.
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

MODULE MO_HAM_SS_BLOWSNOW

!**** *MO_HAM_SS_BLOWSNOW* - Sea salt aerosol (SSA) emission from the
!                            sublimation of blowing saline snow over sea ice
!
!     PURPOSE.
!     --------
!     Additional SSA source over the sea-ice covered fraction of ocean grid
!     points, added to the existing M7 sea salt modes (MODE_ACS, MODE_COS)
!     on top of the open-ocean source of TM5M7_SRC_SS. Default is OFF.
!
!     METHOD.
!     -------
!     Yang et al. (2008) as implemented by Huang and Jaegle (2017) in
!     GEOS-Chem/HEMCO (hcox_seasalt_mod.F90):
!      - threshold 10 m wind for snow transport (Li and Pomeroy, 1997)
!      - bulk sublimation rate of blowing snow, Dery and Yau (2001) eq. 11,
!        corrected for snow age and saltation flux (Yang et al. 2008, eq. 1)
!      - SSA mass flux = sublimation flux * snow salinity * ice fraction
!      - two-parameter gamma size distribution of snow particles
!        (alpha=2, beta=37.5 um), NSSA dry SSA particles per snow particle
!      - mass / number split between ACS and COS at dry radius 0.5 um
!        (M7 mode boundary crdiv(4)).
!     IFS has no snow on sea ice, so snow salinity and snow age are
!     prescribed per hemisphere (Huang and Jaegle 2017 defaults).
!     Near-surface T, q, p are taken from the lowest model level.
!
!     References:
!      Yang, X., Pyle, J. A., and Cox, R. A. (2008), GRL, 35, L16815.
!      Huang, J. and Jaegle, L. (2017), ACP, 17, 3699-3712.
!      Yang, X. et al. (2019), ACP, 19, 8407-8424.
!      Dery, S. J. and Yau, M. K. (2001), BLM, 99, 297-316.
!      Li, L. and Pomeroy, J. W. (1997), J. Appl. Meteorol., 36, 205-213.
!
!     NAMELIST (NAEAER):
!      LSSBLOWSNOW      : switch (default .FALSE.)
!      RBS_SALIN_NH/SH  : snow salinity on sea ice [psu]   (0.1 / 0.03)
!      RBS_AGE_NH/SH    : mean snow age [days]             (3.0 / 1.5)
!      RBS_NSSA         : SSA particles per snow particle  (5.0)
!
!     MODIFICATIONS.
!     --------------
!      Dec 2026 : first implementation (experimental)
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK, JPHOOK
USE YOMCST  , ONLY : RPI

IMPLICIT NONE
PRIVATE

PUBLIC :: LSSBLOWSNOW, RBS_SALIN_NH, RBS_SALIN_SH, RBS_AGE_NH, RBS_AGE_SH, RBS_NSSA
PUBLIC :: SS_BLOWSNOW_EMIS

! Namelist parameters (NAEAER)
LOGICAL         :: LSSBLOWSNOW  = .FALSE.
REAL(KIND=JPRB) :: RBS_SALIN_NH = 0.1_JPRB    ! psu
REAL(KIND=JPRB) :: RBS_SALIN_SH = 0.03_JPRB   ! psu
REAL(KIND=JPRB) :: RBS_AGE_NH   = 3.0_JPRB    ! days
REAL(KIND=JPRB) :: RBS_AGE_SH   = 1.5_JPRB    ! days
REAL(KIND=JPRB) :: RBS_NSSA     = 5.0_JPRB    ! SSA per snow particle

! Constants
REAL(KIND=JPRB), PARAMETER :: ZLS     = 2839.E3_JPRB  ! latent heat of sublimation (J/kg)
REAL(KIND=JPRB), PARAMETER :: ZRV     = 461.5_JPRB    ! J/kg/K
REAL(KIND=JPRB), PARAMETER :: ZKAIR   = 2.16E-2_JPRB  ! thermal conductivity of air (J/m/s/K)
REAL(KIND=JPRB), PARAMETER :: ZRHOICE = 900._JPRB     ! kg/m3
REAL(KIND=JPRB), PARAMETER :: ZRHONACL= 2160._JPRB    ! kg/m3
REAL(KIND=JPRB), PARAMETER :: ZUT0    = 6.975_JPRB    ! reference threshold wind (m/s)
! Dery and Yau (2001) eq. 11 coefficients
REAL(KIND=JPRB), PARAMETER :: ZA(0:9) = (/ 3.78407E-1_JPRB, -8.64089E-2_JPRB, -1.60570E-2_JPRB, &
 &  7.25516E-4_JPRB, -1.25650E-1_JPRB,  2.48430E-2_JPRB, -9.56871E-4_JPRB, &
 &  1.24600E-2_JPRB,  1.56862E-3_JPRB, -2.93002E-4_JPRB /)
! Snow particle gamma size distribution (Yang et al. 2008, eq. 6)
REAL(KIND=JPRB), PARAMETER :: ZGALPHA = 2.0_JPRB      ! shape
REAL(KIND=JPRB), PARAMETER :: ZGBETA  = 37.5_JPRB     ! scale (um)
INTEGER(KIND=JPIM), PARAMETER :: NBSBIN = 200         ! snow diameter bins
REAL(KIND=JPRB), PARAMETER :: ZDSNOW0 = 1.0_JPRB      ! first bin diameter (um)
REAL(KIND=JPRB), PARAMETER :: ZDDSNOW = 2.0_JPRB      ! bin width (um)
REAL(KIND=JPRB), PARAMETER :: ZRDIV   = 0.5_JPRB      ! ACS/COS dry radius boundary (um)

CONTAINS

SUBROUTINE SS_BLOWSNOW_EMIS(KIDIA, KFDIA, KLON, PCI, PCLAKE, PLSM, PGELAT, PWIND, &
 &                          PT, PQ, PAP, PMASS_ACS, PMASS_COS, PNUM_ACS, PNUM_COS)

! Adds blowing-snow SSA fluxes (kg/m2/s and #/m2/s) to the sea salt
! emission arrays of the M7 accumulation and coarse soluble modes.

INTEGER(KIND=JPIM), INTENT(IN)    :: KIDIA, KFDIA, KLON
REAL(KIND=JPRB),    INTENT(IN)    :: PCI(KLON), PCLAKE(KLON), PLSM(KLON)
REAL(KIND=JPRB),    INTENT(IN)    :: PGELAT(KLON)  ! latitude (rad)
REAL(KIND=JPRB),    INTENT(IN)    :: PWIND(KLON)   ! 10 m wind (m/s)
REAL(KIND=JPRB),    INTENT(IN)    :: PT(KLON)      ! lowest level temperature (K)
REAL(KIND=JPRB),    INTENT(IN)    :: PQ(KLON)      ! lowest level specific humidity (kg/kg)
REAL(KIND=JPRB),    INTENT(IN)    :: PAP(KLON)     ! lowest level pressure (Pa)
REAL(KIND=JPRB),    INTENT(INOUT) :: PMASS_ACS(KLON), PMASS_COS(KLON) ! kg/m2/s
REAL(KIND=JPRB),    INTENT(INOUT) :: PNUM_ACS(KLON),  PNUM_COS(KLON)  ! #/m2/s

INTEGER(KIND=JPIM) :: JL, JH, JB, IH
REAL(KIND=JPRB) :: ZSALIN(2), ZAGEH(2), ZAPRIM(2)
REAL(KIND=JPRB) :: ZFMACS(2), ZNPKACS(2), ZNPKCOS(2)  ! mass fraction ACS, number per kg salt
REAL(KIND=JPRB) :: ZDS, ZDDRY, ZPDF, ZMSALT, ZDFAC, ZWM, ZWMA, ZNA, ZNC, ZMT
REAL(KIND=JPRB) :: ZE, ZPICE, ZRHI, ZDIF, ZFK, ZFD, ZPSI, ZQSP, ZUT, ZRAT, ZQS, ZFSALT
REAL(KIND=JPHOOK) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SS_BLOWSNOW_EMIS',0,ZHOOK_HANDLE)

! JH=1: southern, JH=2: northern hemisphere
ZSALIN(1) = RBS_SALIN_SH
ZSALIN(2) = RBS_SALIN_NH
ZAGEH(1)  = RBS_AGE_SH*24._JPRB
ZAGEH(2)  = RBS_AGE_NH*24._JPRB

DO JH = 1, 2
  ! snow-age correction (Yang et al. 2008)
  ZAPRIM(JH) = 1._JPRB/(1.038_JPRB + 0.03758_JPRB*ZAGEH(JH) - 0.00014349_JPRB*ZAGEH(JH)**2 &
   &                  + 1.911315E-7_JPRB*ZAGEH(JH)**3)
  ! size split: integrate gamma number pdf of snow particles; salt mass per
  ! snow particle ~ D^3, each gives RBS_NSSA dry SSA particles
  ZDFAC = (ZSALIN(JH)*ZRHOICE/(1000._JPRB*RBS_NSSA*ZRHONACL))**(1._JPRB/3._JPRB)
  ZWM = 0._JPRB ; ZWMA = 0._JPRB ; ZNA = 0._JPRB ; ZNC = 0._JPRB ; ZMT = 0._JPRB
  ZDS = ZDSNOW0
  DO JB = 1, NBSBIN
    ZPDF   = EXP(-ZDS/ZGBETA)*ZDS**(ZGALPHA-1._JPRB)/(ZGBETA**ZGALPHA*GAMMA(ZGALPHA))*ZDDSNOW
    ZMSALT = ZSALIN(JH)*1.E-3_JPRB*ZRHOICE*RPI/6._JPRB*(ZDS*1.E-6_JPRB)**3  ! kg salt / snow particle
    ZDDRY  = ZDFAC*ZDS                                                       ! dry SSA diameter (um)
    ZMT    = ZMT + ZPDF*ZMSALT
    IF (0.5_JPRB*ZDDRY < ZRDIV) THEN
      ZWMA = ZWMA + ZPDF*ZMSALT
      ZNA  = ZNA  + ZPDF*RBS_NSSA
    ELSE
      ZNC  = ZNC  + ZPDF*RBS_NSSA
    ENDIF
    ZDS = ZDS + ZDDSNOW
  ENDDO
  ZFMACS(JH)  = ZWMA/MAX(ZMT,TINY(ZMT))
  ZNPKACS(JH) = ZNA/MAX(ZMT,TINY(ZMT))   ! # ACS particles per kg emitted salt
  ZNPKCOS(JH) = ZNC/MAX(ZMT,TINY(ZMT))   ! # COS particles per kg emitted salt
ENDDO

DO JL = KIDIA, KFDIA
  ! sea-ice covered ocean only
  IF (PLSM(JL) > 0.5_JPRB .OR. PCLAKE(JL) > 0.5_JPRB .OR. PCI(JL) <= 0._JPRB) CYCLE
  IH = 2
  IF (PGELAT(JL) < 0._JPRB) IH = 1

  ! threshold 10 m wind (Li and Pomeroy 1997)
  ZUT = ZUT0 + 0.0033_JPRB*(PT(JL) - 273.15_JPRB + 27.27_JPRB)**2
  IF (PWIND(JL) <= ZUT) CYCLE

  ! relative humidity w.r.t. ice
  ZE    = PAP(JL)*PQ(JL)/(0.622_JPRB + 0.378_JPRB*PQ(JL))
  ZPICE = 10._JPRB**(-2663.5_JPRB/PT(JL) + 12.537_JPRB)
  ZRHI  = MIN(ZE/ZPICE, 1._JPRB)
  IF (ZRHI >= 1._JPRB) CYCLE

  ! Dery and Yau (2001) sublimation rate (mm/day SWE)
  ZDIF = 2.178E-5_JPRB*(1.E5_JPRB/PAP(JL))*(PT(JL)/273.15_JPRB)**1.81_JPRB
  ZFK  = (ZLS/(ZRV*PT(JL)) - 1._JPRB)*ZLS/(ZKAIR*PT(JL))
  ZFD  = ZRV*PT(JL)/(ZDIF*ZPICE)
  ZPSI = -1.E12_JPRB*(ZRHI - 1._JPRB)/(2._JPRB*ZRHOICE*(ZFK + ZFD))
  ZQSP = ZA(0) + ZA(1)*ZPSI + ZA(2)*ZPSI**2 + ZA(3)*ZPSI**3 + ZA(4)*PWIND(JL)       &
   &   + ZA(5)*ZPSI*PWIND(JL) + ZA(6)*PWIND(JL)*ZPSI**2 + ZA(7)*PWIND(JL)**2       &
   &   + ZA(8)*ZPSI*PWIND(JL)**2 + ZA(9)*PWIND(JL)**3
  ZQSP = MAX(ZQSP, 0._JPRB)

  ! saltation flux ratio Qb(Ut)/Qb(Ut0) (friction velocity cancels)
  ZRAT = ((1._JPRB - ZUT/PWIND(JL))/(1._JPRB - ZUT0/PWIND(JL)))**2.59_JPRB

  ! bulk sublimation flux (kg/m2/s), Yang et al. (2008) eq. 1
  ZQS = 1.1574E-5_JPRB*ZAPRIM(IH)*ZQSP*ZRAT

  ! salt mass flux over the ice fraction (kg/m2/s)
  ZFSALT = ZQS*ZSALIN(IH)*1.E-3_JPRB*MIN(PCI(JL), 1._JPRB)

  PMASS_ACS(JL) = PMASS_ACS(JL) + ZFSALT*ZFMACS(IH)
  PMASS_COS(JL) = PMASS_COS(JL) + ZFSALT*(1._JPRB - ZFMACS(IH))
  PNUM_ACS(JL)  = PNUM_ACS(JL)  + ZFSALT*ZNPKACS(IH)
  PNUM_COS(JL)  = PNUM_COS(JL)  + ZFSALT*ZNPKCOS(IH)
ENDDO

IF (LHOOK) CALL DR_HOOK('SS_BLOWSNOW_EMIS',1,ZHOOK_HANDLE)

END SUBROUTINE SS_BLOWSNOW_EMIS

END MODULE MO_HAM_SS_BLOWSNOW
