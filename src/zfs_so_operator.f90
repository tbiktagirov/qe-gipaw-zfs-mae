!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!=============================================================================
MODULE zfs_so_module
  !===========================================================================
  !
  ! ... Spin-orbit (SO) operator for the second-order SO contribution to the
  ! ... magnetic anisotropy energy / zero-field splitting (zfs_so.f90).
  ! ...
  ! ... GIPAW form of the SO operator (Pauli), collinear spin:
  ! ...
  ! ...   H_SO,a = a2gp8 * sigma * [ (grad V_loc x p)_a
  ! ...            + sum_R sum_ij |p_Ri> (L_a)_ij f_R,ij <p_Rj| ]
  ! ...
  ! ... with a2gp8 = alpha^2 g'/8, sigma = +1 (spin up) / -1 (spin down),
  ! ... and f_R,ij = <phi_i|1/r dV_ae/dr|phi_j> - <phi~_i|1/r dV_ps/dr|phi~_j>.
  ! ... Operator form: D. Ceresoli, U. Gerstmann, A. P. Seitsonen, F. Mauri,
  ! ... Phys. Rev. B 81, 060409(R) (2010) (as also used in QE-CONVERSE);
  ! ... T. Biktagirov, U. Gerstmann, Phys. Rev. Research 2, 023071 (2020),
  ! ... Eqs. (4)-(5).
  ! ...
  ! ... Ingredients taken from public QE / QE-GIPAW 7.5:
  ! ...   radial_integral_paramagnetic_so (f_R,ij, g-tensor setup), lx, ly, lz,
  ! ...   alpha, gprime, paw_recon, paw_vkb (init_gipaw_2), fft_gradient_r2r.
  ! ... f_R,ij is used in symmetrized form, rint_so = (f_ij + f_ji)/2: GIPAW
  ! ... integrates each pair up to the cutoff radius of projector i only, so
  ! ... f_ij /= f_ji for projectors of one channel with different radii; the
  ! ... symmetrized form keeps the on-site operator Hermitian.
  ! ...
  ! ... The operator is applied stand-alone; it is not added to the
  ! ... Kohn-Sham Hamiltonian.  Units: Rydberg.
  !
  USE kinds,      ONLY : dp
  !
  IMPLICIT NONE
  SAVE
  !
  ! Debug output (per-direction/k/channel contractions, Green's-function
  ! iterations and residuals, regression file <prefix>.zfs_so.dat).
  ! Production builds: off. Enable with -D__ZFS_DEBUG (e.g. in DFLAGS).
#if defined(__ZFS_DEBUG)
  LOGICAL, PARAMETER :: zfs_debug = .true.
#else
  LOGICAL, PARAMETER :: zfs_debug = .false.
#endif
  !
  REAL(dp) :: lambda_so(3) = 0.d0           ! unit vector of the SO direction a
  REAL(dp) :: a2gp8                         ! alpha^2 g' / 8
  REAL(dp), ALLOCATABLE :: dvrs(:,:,:)      ! grad V_loc on the smooth grid (nnr,nspin,3)
  REAL(dp), ALLOCATABLE :: rint_so(:,:,:)   ! symmetrized on-site SO radial integrals
  !
  ! ... validation only (debug builds, input keyword so_sos_check):
  ! ... 0 = off, 1 = sum over the bands in the wavefunction file,
  ! ... 2 = sum over all eigenstates of the full plane-wave basis (serial)
  INTEGER :: zfs_so_sos_check = 0
  !
  ! ... cyclic index pairs for the cross product: (grad V x p)_a = d_ii V p_jj - d_jj V p_ii
  INTEGER, PARAMETER :: ind_so(2,3) = RESHAPE( (/ 2,3, 3,1, 1,2 /), (/2,3/) )
  !
CONTAINS
  !
  !---------------------------------------------------------------------------
  SUBROUTINE zfs_so_setup
    !---------------------------------------------------------------------------
    !
    ! ... constants, grad V_loc, and a check of the GIPAW data per species
    !
    USE gipaw_module,  ONLY : alpha, gprime, iverbosity, radial_integral_paramagnetic_so
    USE paw_gipaw,     ONLY : paw_recon
    USE ions_base,     ONLY : ntyp => nsp, atm
    USE scf,           ONLY : vrs
    USE lsda_mod,      ONLY : nspin
    USE fft_base,      ONLY : dffts
    USE io_global,     ONLY : stdout
    IMPLICIT NONE
    INTEGER :: nt, il1, il2, l1, l2, nb
    REAL(dp) :: asym, rmax
    !
    a2gp8 = alpha*alpha*gprime/8.0_dp
    !
    ! ... symmetrized on-site radial integrals
    nb = SIZE(radial_integral_paramagnetic_so, 1)
    IF ( ALLOCATED(rint_so) ) DEALLOCATE( rint_so )
    ALLOCATE( rint_so(nb,nb,ntyp) )
    rint_so(:,:,:) = 0.d0
    DO nt = 1, ntyp
       asym = 0.d0; rmax = 0.d0
       DO il1 = 1, paw_recon(nt)%paw_nbeta
          DO il2 = 1, paw_recon(nt)%paw_nbeta
             rint_so(il1,il2,nt) = 0.5d0 * ( radial_integral_paramagnetic_so(il1,il2,nt) &
                                           + radial_integral_paramagnetic_so(il2,il1,nt) )
             asym = MAX( asym, ABS( radial_integral_paramagnetic_so(il1,il2,nt) &
                                  - radial_integral_paramagnetic_so(il2,il1,nt) ) )
             rmax = MAX( rmax, ABS(radial_integral_paramagnetic_so(il1,il2,nt)) )
          ENDDO
       ENDDO
       IF ( asym > 1.d-6*rmax ) THEN
          WRITE(stdout,'(/,5X,"WARNING: SO radial integrals of species ",A," are not symmetric", &
               &" (max. |f_ij - f_ji| = ",ES9.2,", max. |f_ij| = ",ES9.2,").")') TRIM(atm(nt)), asym, rmax
          WRITE(stdout,'(5X,"         The projectors of a channel have different cutoff radii;", &
               &" the symmetrized integrals are used.")')
       ENDIF
    ENDDO
    !
    DO nt = 1, ntyp
       IF ( paw_recon(nt)%paw_nbeta == 0 ) THEN
          WRITE(stdout,'(/,5X,"WARNING: Missing GIPAW reconstruction data for species ",A,".")') TRIM(atm(nt))
          WRITE(stdout,'(5X,"         Its PAW on-site SO terms are not included (the plane-wave SO")')
          WRITE(stdout,'(5X,"         term still contains it). SO and combined SS+SO results may be incomplete.")')
       ELSEIF ( .NOT. paw_recon(nt)%vloc_present ) THEN
          WRITE(stdout,'(/,5X,"WARNING: Missing GIPAW local-potential data for species ",A,".")') TRIM(atm(nt))
          WRITE(stdout,'(5X,"         Corresponding PAW on-site SO integrals are zero.")')
          WRITE(stdout,'(5X,"         SO and combined SS+SO results may be incomplete.")')
       ENDIF
    ENDDO
    !
    IF ( iverbosity > 20 ) THEN
       WRITE(stdout,'(7X,"a2gp8 = alpha^2 g''/8      : ",ES20.12)') a2gp8
       WRITE(stdout,'(/,5X,"SO radial integrals <phi_i|1/r dV/dr|phi_j>, AE - PS (Ry/bohr^2):")')
       WRITE(stdout,'(5X,"type  i  j   l    integral")')
       DO nt = 1, ntyp
          DO il1 = 1, paw_recon(nt)%paw_nbeta
             l1 = paw_recon(nt)%psphi(il1)%label%l
             DO il2 = 1, paw_recon(nt)%paw_nbeta
                l2 = paw_recon(nt)%psphi(il2)%label%l
                IF ( l1 /= l2 .OR. l1 == 0 ) CYCLE
                WRITE(stdout,'(5X,A4,2I3,I4,ES24.14)') atm(nt), il1, il2, l1, &
                     rint_so(il1,il2,nt)
             ENDDO
          ENDDO
       ENDDO
       WRITE(stdout,*)
    ENDIF
    !
    ALLOCATE( dvrs(dffts%nnr,nspin,3) )
    CALL set_dvrs( vrs, nspin )
    !
  END SUBROUTINE zfs_so_setup
  !
  !---------------------------------------------------------------------------
  SUBROUTINE zfs_so_cleanup
    !---------------------------------------------------------------------------
    IF ( ALLOCATED(dvrs) ) DEALLOCATE( dvrs )
    IF ( ALLOCATED(rint_so) ) DEALLOCATE( rint_so )
  END SUBROUTINE zfs_so_cleanup
  !
  !---------------------------------------------------------------------------
  SUBROUTINE zfs_so_set_direction( ipol )
    !---------------------------------------------------------------------------
    ! ... SO operator along the Cartesian direction ipol
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ipol
    lambda_so(:) = 0.d0
    lambda_so(ipol) = 1.d0
  END SUBROUTINE zfs_so_set_direction
  !
  !---------------------------------------------------------------------------
  SUBROUTINE zfs_so_h_psi( ik, ispin, m, psi, hpsi )
    !---------------------------------------------------------------------------
    !
    ! ... hpsi = H_SO,a psi for m bands at k-point ik, spin ispin.
    ! ... paw_vkb must be initialized for k-point ik by the caller.
    !
    USE wvfct,          ONLY : npwx
    USE klist,          ONLY : ngk, igk_k
    USE fft_base,       ONLY : dffts
    USE fft_interfaces, ONLY : fwfft, invfft
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, ispin, m
    COMPLEX(dp), INTENT(IN)  :: psi(npwx,m)
    COMPLEX(dp), INTENT(OUT) :: hpsi(npwx,m)
    COMPLEX(dp), ALLOCATABLE :: psic(:)
    INTEGER :: ibnd, npw
    !
    npw = ngk(ik)
    hpsi(:,:) = (0.d0,0.d0)
    !
    ! ... PAW on-site term (G space)
    CALL so_onsite( npwx, npw, m, psi, hpsi, ispin )
    !
    ! ... plane-wave term, added in real space
    ALLOCATE( psic(dffts%nnr) )
    DO ibnd = 1, m
       psic(:) = (0.d0,0.d0)
       psic(dffts%nl(igk_k(1:npw,ik))) = hpsi(1:npw,ibnd)
       CALL invfft( 'Wave', psic, dffts )
       CALL so_planewave( ik, npw, psi(1,ibnd), psic, ispin )
       CALL fwfft( 'Wave', psic, dffts )
       hpsi(1:npw,ibnd) = psic(dffts%nl(igk_k(1:npw,ik)))
       hpsi(npw+1:npwx,ibnd) = (0.d0,0.d0)
    ENDDO
    DEALLOCATE( psic )
    !
  END SUBROUTINE zfs_so_h_psi
  !
  !---------------------------------------------------------------------------
  SUBROUTINE so_onsite( lda, n, m, psi, hpsi, ispin )
    !---------------------------------------------------------------------------
    !
    ! ... hpsi = hpsi + i sum_R sum_ij |p_Ri> c_ij <p_Rj|psi>,
    ! ... c_ij = -a2gp8 sigma (lambda . L)_ij f_R,ij  (lx, ly, lz of GIPAW are
    ! ... the L matrices without the factor 1/i; hence the overall factor i)
    !
    USE gipaw_module, ONLY : lx, ly, lz
    USE paw_gipaw,    ONLY : paw_vkb, paw_nkb, paw_recon
    USE ions_base,    ONLY : nat, ntyp => nsp, ityp
    USE becmod,       ONLY : calbec
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: lda, n, m, ispin
    COMPLEX(dp), INTENT(IN)    :: psi(lda,m)
    COMPLEX(dp), INTENT(INOUT) :: hpsi(lda,m)
    COMPLEX(dp), ALLOCATABLE :: proj(:,:), coef(:,:)
    REAL(dp) :: sigma, c
    INTEGER :: nt, na, ih, jh, ikb, jkb, ioff, nbs1, nbs2, l1, l2, lm1, lm2
    !
    IF ( paw_nkb == 0 .OR. m == 0 ) RETURN
    sigma = 1.d0; IF ( ispin == 2 ) sigma = -1.d0
    !
    ALLOCATE( proj(paw_nkb,m), coef(paw_nkb,m) )
    CALL calbec( n, paw_vkb, psi, proj, m )
    coef(:,:) = (0.d0,0.d0)
    !
    ioff = 0
    DO nt = 1, ntyp
       DO na = 1, nat
          IF ( ityp(na) /= nt ) CYCLE
          DO ih = 1, paw_recon(nt)%paw_nh
             l1   = paw_recon(nt)%paw_nhtol(ih)
             IF ( l1 == 0 ) CYCLE
             nbs1 = paw_recon(nt)%paw_indv(ih)
             lm1  = paw_recon(nt)%paw_nhtom(ih) + l1**2
             DO jh = 1, paw_recon(nt)%paw_nh
                l2 = paw_recon(nt)%paw_nhtol(jh)
                IF ( l2 /= l1 ) CYCLE
                nbs2 = paw_recon(nt)%paw_indv(jh)
                lm2  = paw_recon(nt)%paw_nhtom(jh) + l2**2
                c = - a2gp8 * sigma * rint_so(nbs1,nbs2,nt) * &
                    ( lambda_so(1)*lx(lm1,lm2) + lambda_so(2)*ly(lm1,lm2) &
                    + lambda_so(3)*lz(lm1,lm2) )
                ikb = ioff + ih
                jkb = ioff + jh
                coef(ikb,1:m) = coef(ikb,1:m) + c * proj(jkb,1:m)
             ENDDO
          ENDDO
          ioff = ioff + paw_recon(nt)%paw_nh
       ENDDO
    ENDDO
    !
    CALL ZGEMM( 'N', 'N', n, m, paw_nkb, (0.d0,1.d0), paw_vkb, lda, &
                coef, paw_nkb, (1.d0,0.d0), hpsi, lda )
    !
    DEALLOCATE( proj, coef )
    !
  END SUBROUTINE so_onsite
  !
  !---------------------------------------------------------------------------
  SUBROUTINE so_planewave( ik, n, psi, psic, ispin )
    !---------------------------------------------------------------------------
    !
    ! ... psic(r) = psic(r) + a2gp8 sigma [ grad V_loc x (k+G)psi ]_a (r)
    !
    USE klist,          ONLY : xk, igk_k
    USE gvect,          ONLY : g
    USE cell_base,      ONLY : tpiba
    USE fft_base,       ONLY : dffts
    USE fft_interfaces, ONLY : invfft
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ik, n, ispin
    COMPLEX(dp), INTENT(IN)    :: psi(n)
    COMPLEX(dp), INTENT(INOUT) :: psic(dffts%nnr)
    COMPLEX(dp), ALLOCATABLE :: ppsi(:,:)
    REAL(dp) :: sigma
    INTEGER :: ipol, ia, ii, jj
    !
    sigma = 1.d0; IF ( ispin == 2 ) sigma = -1.d0
    !
    ! ... (k+G) psi in real space, three Cartesian components
    ALLOCATE( ppsi(dffts%nnr,3) )
    ppsi(:,:) = (0.d0,0.d0)
    DO ipol = 1, 3
       ppsi(dffts%nl(igk_k(1:n,ik)),ipol) = &
            ( xk(ipol,ik) + g(ipol,igk_k(1:n,ik)) ) * tpiba * psi(1:n)
       CALL invfft( 'Wave', ppsi(:,ipol), dffts )
    ENDDO
    !
    DO ia = 1, 3
       IF ( lambda_so(ia) == 0.d0 ) CYCLE
       ii = ind_so(1,ia)
       jj = ind_so(2,ia)
       psic(:) = psic(:) + lambda_so(ia) * a2gp8 * sigma * &
                 ( dvrs(:,ispin,ii)*ppsi(:,jj) - dvrs(:,ispin,jj)*ppsi(:,ii) )
    ENDDO
    !
    DEALLOCATE( ppsi )
    !
  END SUBROUTINE so_planewave
  !
  !---------------------------------------------------------------------------
  SUBROUTINE set_dvrs( vrs, nspin )
    !---------------------------------------------------------------------------
    !
    ! ... gradient of the total local potential on the smooth grid
    ! ... (QE's fft_gradient_r2r)
    !
    USE fft_base,  ONLY : dffts, dfftp
    USE gvect,     ONLY : g
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nspin
    REAL(dp), INTENT(IN) :: vrs(dfftp%nnr,nspin)
    REAL(dp), ALLOCATABLE :: grad(:,:)
    INTEGER :: is, ipol
    !
    ALLOCATE( grad(3,dffts%nnr) )
    DO is = 1, nspin
       CALL fft_gradient_r2r( dffts, vrs(1,is), g, grad )
       DO ipol = 1, 3
          dvrs(1:dffts%nnr,is,ipol) = grad(ipol,1:dffts%nnr)
       ENDDO
    ENDDO
    DEALLOCATE( grad )
    !
  END SUBROUTINE set_dvrs
  !
END MODULE zfs_so_module
