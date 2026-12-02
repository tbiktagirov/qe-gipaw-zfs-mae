!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
SUBROUTINE zfs_greenfunction(ik, jk, psi, g_psi, q, lter_out, resid_out)
  !-----------------------------------------------------------------------
  !
  ! ... Apply the Green function of the spin channel of k-point jk to
  ! ... the occupied states of k-point ik (source and intermediate spin
  ! ... channels may differ):
  ! ...
  ! ...   [H_jk^(0) + alpha_pv P_v(jk) - e_i(ik)] |g_i> = - Q_jk |psi_i>
  ! ...
  ! ... where H^(0) is the unperturbed SCALAR Kohn-Sham Hamiltonian (QE h_psi,
  ! ... no spin-orbit), P_v(jk)/Q_jk = 1 - P_v(jk) project on the occupied/
  ! ... unoccupied states of jk.  Units: on output g_psi is in 1/Hartree.
  ! ...
  ! ... Only norm-conserving pseudopotentials and insulating occupations.
  !
  USE kinds,                 ONLY : DP
  USE io_global,             ONLY : stdout
  USE becmod,                ONLY : becp, calbec, allocate_bec_type, deallocate_bec_type
  USE wvfct,                 ONLY : nbnd, et, npwx, g2kin, current_k
  USE gvect,                 ONLY : g
  USE cell_base,             ONLY : tpiba
  USE klist,                 ONLY : xk, igk_k, ngk, lgauss
  USE lsda_mod,              ONLY : current_spin, isk
  USE uspp,                  ONLY : nkb, vkb, okvan
  USE uspp_init,             ONLY : init_us_2
  USE io_files,              ONLY : nwordwfc, iunwfc
  USE buffers,               ONLY : get_buffer
  USE mp_pools,              ONLY : intra_pool_comm
  USE mp,                    ONLY : mp_sum
  USE gipaw_module,          ONLY : nbnd_occ, conv_threshold, evq, iverbosity
  USE zfs_so_module,         ONLY : zfs_debug
  !
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ik, jk
  COMPLEX(DP), INTENT(INOUT) :: psi(npwx,nbnd)    ! H_SO psi on input; -Q H_SO psi on output
  COMPLEX(DP), INTENT(OUT)   :: g_psi(npwx,nbnd)
  REAL(DP), INTENT(IN)       :: q(3)
  INTEGER,  INTENT(OUT)      :: lter_out
  REAL(DP), INTENT(OUT)      :: resid_out
  !
  REAL(DP), PARAMETER :: ryd_to_hartree = 0.5d0
  COMPLEX(DP), ALLOCATABLE :: ps(:,:), work(:), ah(:,:)
  REAL(DP), ALLOCATABLE :: h_diag(:,:), eprec(:)
  REAL(DP) :: anorm, thresh, gk(3), rnorm, bnorm
  INTEGER :: ibnd, ig, lter, npw, nocc_i, nocc_j
  LOGICAL :: conv_root
  COMPLEX(DP), EXTERNAL :: zdotc
  EXTERNAL :: ch_psi_all, cg_psi
  !
  CALL start_clock('zfs_greenf')
  !
  IF ( okvan ) CALL errore('zfs_greenfunction', 'ultrasoft/PAW pseudopotentials not supported', 1)
  IF ( lgauss ) CALL errore('zfs_greenfunction', 'smearing (metals) not supported', 1)
  IF ( SUM(ABS(q)) > 1.d-10 ) CALL errore('zfs_greenfunction', 'only q = 0 is supported', 1)
  IF ( ngk(ik) /= ngk(jk) .OR. SUM(ABS(xk(:,ik)-xk(:,jk))) > 1.d-8 ) &
     CALL errore('zfs_greenfunction', 'ik and jk must be the same k-point', 1)
  !
  npw    = ngk(jk)
  nocc_i = nbnd_occ(ik)
  nocc_j = nbnd_occ(jk)
  !
  ALLOCATE( work(npwx), ps(nbnd,nbnd), h_diag(npwx,nbnd), eprec(nbnd) )
  CALL allocate_bec_type( nkb, nbnd, becp )
  !
  !====================================================================
  ! apply -Q_{jk} to the r.h.s.
  !====================================================================
  ! occupied states of the intermediate spin channel jk
  CALL get_buffer( evq, nwordwfc, iunwfc, jk )
  !
  ! ps(i,j) = <evq(i)|psi(j)>,  evq[npw x nocc_j]^H * psi[npw x nocc_i]
  ps = (0.d0,0.d0)
  IF ( nocc_j > 0 .AND. nocc_i > 0 ) &
     CALL zgemm( 'C', 'N', nocc_j, nocc_i, npw, (1.d0,0.d0), evq(1,1), &
                 npwx, psi(1,1), npwx, (0.d0,0.d0), ps(1,1), nbnd )
  CALL mp_sum( ps, intra_pool_comm )
  !
  ! |psi> = -(1 - |evq><evq|) |psi>
  IF ( nocc_j > 0 .AND. nocc_i > 0 ) THEN
     CALL zgemm( 'N', 'N', npw, nocc_i, nocc_j, (1.d0,0.d0), evq(1,1), &
                 npwx, ps(1,1), nbnd, (-1.d0,0.d0), psi(1,1), npwx )
  ELSE
     psi(:,1:nocc_i) = -psi(:,1:nocc_i)
  ENDIF
  psi(npw+1:npwx,:) = (0.d0,0.d0)
  !
  !====================================================================
  ! solve the linear system with the Hamiltonian of jk
  !====================================================================
  thresh = sqrt(conv_threshold)   ! residual tolerance per band
  !
  ! kinetic energy at jk (+q)
  DO ig = 1, npw
     gk(1) = (xk(1,jk) + g(1,igk_k(ig,jk)) + q(1)) * tpiba
     gk(2) = (xk(2,jk) + g(2,igk_k(ig,jk)) + q(2)) * tpiba
     gk(3) = (xk(3,jk) + g(3,igk_k(ig,jk)) + q(3)) * tpiba
     g2kin(ig) = gk(1)**2 + gk(2)**2 + gk(3)**2
  ENDDO
  !
  ! preconditioning of the linear system
  DO ibnd = 1, nbnd
     work = (0.d0,0.d0)
     DO ig = 1, npw
        work(ig) = g2kin(ig) * evq(ig,ibnd)
     ENDDO
     eprec(ibnd) = 1.35d0 * zdotc( npw, evq(1,ibnd), 1, work, 1 )
  ENDDO
  CALL mp_sum( eprec, intra_pool_comm )
  h_diag = 0.d0
  DO ibnd = 1, nbnd
     DO ig = 1, npw
        h_diag(ig,ibnd) = 1.d0 / MAX( 1.0d0, g2kin(ig) / eprec(ibnd) )
     ENDDO
  ENDDO
  !
  ! Hamiltonian of jk: k-point, spin, nonlocal projectors
  current_k = jk
  current_spin = isk(jk)
  CALL init_us_2( npw, igk_k(1,jk), xk(1,jk), vkb )
  CALL calbec( npw, vkb, psi, becp, nbnd )
  !
  g_psi(:,:) = (0.d0,0.d0)
  conv_root = .true.
  !
  ! e = et(:,ik): energies of the source states;  the 'ik' argument of
  ! cgsolve_all/ch_psi_all is jk: P_v projects on the nbnd_occ(jk) states evq
  CALL cgsolve_all( ch_psi_all, cg_psi, et(1,ik), psi, g_psi, &
                    h_diag, npwx, npw, thresh, jk, lter, conv_root, anorm, &
                    nocc_i, 1 )
  !
  lter_out = lter
  ! cgsolve_all returns conv_root = .false. only when its iteration limit
  ! is exhausted before every band reaches the tolerance thresh
  IF ( .NOT. conv_root ) THEN
     WRITE(stdout,'(5X,"WARNING: SO Green''s-function solver not converged for ", &
          &"k-point pair (ik,jk) = (",I0,",",I0,")")') ik, jk
     WRITE(stdout,'(5X,"         iteration limit reached (",I0," iterations); ", &
          &"mean residual ",ES9.2,", tolerance ",ES9.2)') lter, anorm, thresh
  ENDIF
  !
  ! residual check: || (H + alpha_pv P_v - e) g + Q psi || / || Q psi ||
  resid_out = -1.d0
  IF ( zfs_debug .AND. nocc_i > 0 ) THEN   ! residual check: debug output only
     ALLOCATE( ah(npwx,nocc_i) )
     CALL ch_psi_all( npw, g_psi, ah, et(1,ik), jk, nocc_i )
     rnorm = 0.d0; bnorm = 0.d0
     DO ibnd = 1, nocc_i
        ah(1:npw,ibnd) = ah(1:npw,ibnd) - psi(1:npw,ibnd)
        rnorm = rnorm + DBLE( zdotc(npw, ah(1,ibnd), 1, ah(1,ibnd), 1) )
        bnorm = bnorm + DBLE( zdotc(npw, psi(1,ibnd), 1, psi(1,ibnd), 1) )
     ENDDO
     CALL mp_sum( rnorm, intra_pool_comm )
     CALL mp_sum( bnorm, intra_pool_comm )
     IF ( bnorm > 0.d0 ) resid_out = SQRT(rnorm/bnorm)
     DEALLOCATE( ah )
  ENDIF
  !
  ! convert to Hartree
  g_psi(:,:) = g_psi(:,:) / ryd_to_hartree
  !
  FLUSH(stdout)
  DEALLOCATE( work, h_diag, eprec, ps )
  CALL deallocate_bec_type( becp )
  CALL stop_clock('zfs_greenf')
  !
END SUBROUTINE zfs_greenfunction
