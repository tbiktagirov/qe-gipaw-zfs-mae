!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
! Written by T. Biktagirov
!
!--------------------------------------------------------
SUBROUTINE zfs_so_PK( e_so )
  !--------------------------------------------------------
  !
  ! ... Called from zfs_anisotropy (job = 'zfs' | 'mae').
  ! ... e_so: symmetrized SO energy tensor E (cm^-1, trace included).
  !
  ! ... SO contribution to the MAE/ZFS tensor by second-order perturbation
  ! ... theory, Pederson-Khanna-type formulation:
  ! ...
  ! ...   E_ab = sum_{s,s'} sum_{o in s} w_o Re < psi_o^s | H_b^{SO,s'} G^{s'}(e_o) H_a^{SO,s} | psi_o^s >
  ! ...
  ! ... [T. Biktagirov, U. Gerstmann, Phys. Rev. Research 2, 023071 (2020)]
  ! ...
  ! ... Loop over k-points and the four spin-channel combinations
  ! ... (a->a, a->b, b->a, b->b): SO operator applied to the occupied states
  ! ... of ik, Green's function of the spin channel of jk (zfs_greenfunction,
  ! ... scalar H^(0)), contraction with the SO operator of the spin channel
  ! ... of jk, split into PAW on-site and plane-wave parts. All three
  ! ... Cartesian directions of the first SO operator are computed in one run.
  ! ...
  ! ... Parallelization: plane-wave (G-vector) parallelization within one pool.
  ! ... k-point pools (-nk > 1), band groups, images, task groups are not supported.
  !
  USE kinds,                  ONLY : dp
  USE io_global,              ONLY : stdout, ionode
  USE io_files,               ONLY : nwordwfc, iunwfc, prefix
  USE ions_base,              ONLY : nat, ityp, ntyp => nsp
  USE wavefunctions,          ONLY : evc
  USE wvfct,                  ONLY : nbnd, npwx, wg, current_k
  USE klist,                  ONLY : xk, nks, nkstot, ngk, igk_k, lgauss, nelup, neldw, &
                                     two_fermi_energies, tot_magnetization
  USE lsda_mod,               ONLY : isk, nspin
  USE cell_base,              ONLY : tpiba
  USE gvect,                  ONLY : g
  USE uspp,                   ONLY : okvan
  USE becmod,                 ONLY : calbec
  USE buffers,                ONLY : get_buffer
  USE symme,                  ONLY : symmatrix
  USE mp,                     ONLY : mp_sum
  USE mp_pools,               ONLY : intra_pool_comm, npool
  USE mp_bands,               ONLY : nbgrp
  USE mp_images,              ONLY : nimage
  USE fft_base,               ONLY : dffts
  USE fft_interfaces,         ONLY : fwfft, invfft
  USE paw_gipaw,              ONLY : paw_vkb, paw_nkb, paw_recon
  USE gipaw_module,           ONLY : nbnd_occ, lx, ly, lz, iverbosity, job
  USE zfs_so_module,          ONLY : zfs_so_setup, zfs_so_cleanup, zfs_so_set_direction, &
                                     zfs_so_h_psi, lambda_so, a2gp8, dvrs, &
                                     ind_so, zfs_debug, rint_so, zfs_so_sos_check
  IMPLICIT NONE
  REAL(dp), INTENT(OUT) :: e_so(3,3)
  CHARACTER(len=1), PARAMETER :: xyz(3) = (/ 'x', 'y', 'z' /)
  !-constants-
  REAL(dp), PARAMETER :: Eh_to_cm = 219474.63068_dp
  !-----------
  COMPLEX(dp) :: zfs_so_ipol(3), zfs_so_iaa(3), zfs_so_ibb(3), zfs_so_iab(3), zfs_so_iba(3)
  COMPLEX(dp) :: zfs_so_ipol_tot(3), zfs_sos(3)
  REAL(dp) :: zfs_so_full(3,3), zfs_so_aa(3,3), zfs_so_bb(3,3), zfs_so_ab(3,3), zfs_so_ba(3,3)
  REAL(dp) :: zfs_so_full_im(3,3), zfs_so_full_raw(3,3)
  COMPLEX(dp), ALLOCATABLE :: g_hSO_evc(:,:), aux_hSO_evc(:,:)
  COMPLEX(dp), ALLOCATABLE :: paw_becp_ik(:,:), chi_save(:,:)
  INTEGER :: ipol, jpol, nk, ik, jk, nks2, npw, nocc_i, lter, iunreg
  INTEGER :: current_spin_i, current_spin_j
  REAL(dp) :: factor, trace, dii(3), axis(3,3), resid, spin_s, s_factor
  REAL(dp) :: q0(3) = 0.d0
  CHARACTER(len=2) :: chan
  !
  CALL start_clock('zfs_so')
  !
  ! ... checks
  IF ( nspin /= 2 ) CALL errore('zfs_so_PK', 'SO-ZFS requires nspin = 2 (LSDA)', 1)
  IF ( okvan ) CALL errore('zfs_so_PK', 'SO-ZFS: only norm-conserving pseudopotentials', 1)
  IF ( lgauss ) CALL errore('zfs_so_PK', 'SO-ZFS: only insulating (fixed) occupations', 1)
  IF ( npool > 1 .OR. nks /= nkstot ) &
     CALL errore('zfs_so_PK', 'SO-ZFS: k-point pools (-nk > 1) are not supported', 1)
  IF ( nbgrp > 1 ) CALL errore('zfs_so_PK', 'SO-ZFS: band groups are not supported', 1)
  IF ( nimage > 1 ) CALL errore('zfs_so_PK', 'SO-ZFS: images (-ni > 1) are not supported', 1)
  IF ( dffts%has_task_groups ) CALL errore('zfs_so_PK', 'SO-ZFS: task groups (-nt > 1) are not supported', 1)
  ! ... S = 0 (e.g. broken-symmetry/antiferromagnetic determinants): the second-order
  ! ... SO energy has no spin-Hamiltonian meaning and can diverge (degenerate levels)
  spin_s = 0.5d0 * ABS(nelup - neldw)
  IF ( .NOT. two_fermi_energies ) spin_s = 0.5d0 * ABS(tot_magnetization)
  IF ( spin_s < 0.25d0 ) CALL errore('zfs_so_PK', 'SO-ZFS: not defined for S = 0', 1)
  nks2 = nks/2
  DO nk = 1, nks2
     IF ( isk(nk) /= 1 .OR. isk(nk+nks2) /= 2 .OR. &
          SUM(ABS(xk(:,nk)-xk(:,nk+nks2))) > 1.d-8 ) &
        CALL errore('zfs_so_PK', 'unexpected LSDA k-point ordering', nk)
  ENDDO
  !
  CALL zfs_so_setup
  !
  ! ... zero all accumulators
  zfs_so_full = 0.d0; zfs_so_aa = 0.d0; zfs_so_bb = 0.d0
  zfs_so_ab = 0.d0;   zfs_so_ba = 0.d0; zfs_so_full_im = 0.d0
  !
  IF ( ionode .AND. zfs_debug ) THEN
     iunreg = 77
     OPEN( UNIT=iunreg, FILE=TRIM(prefix)//'.zfs_so.dat', STATUS='unknown', FORM='formatted' )
     WRITE(iunreg,'("# SO-ZFS regression data (raw, Hartree-convention as in code: E * 4)")')
     WRITE(iunreg,'("# a2gp8 ",ES24.16)') a2gp8
     CALL write_radial_integrals( iunreg )
     WRITE(iunreg,'("# ipol nk ik jk chan  lter  resid   Re(E_a,x) Re(E_a,y) Re(E_a,z)  Im(E_a,x) Im(E_a,y) Im(E_a,z)")')
  ENDIF
  !
  ALLOCATE( g_hSO_evc(npwx,nbnd), aux_hSO_evc(npwx,nbnd) )
  ALLOCATE( paw_becp_ik(paw_nkb,nbnd) )
  IF ( zfs_so_sos_check > 0 ) ALLOCATE( chi_save(npwx,nbnd) )
  !
  !=====================================================================
  ! loop over the direction of the first SO operator
  !=====================================================================
  DO ipol = 1, 3
     !
     CALL zfs_so_set_direction( ipol )
     !
     zfs_so_ipol_tot(:) = (0.d0,0.d0)
     zfs_so_iaa(:) = (0.d0,0.d0)
     zfs_so_ibb(:) = (0.d0,0.d0)
     zfs_so_iab(:) = (0.d0,0.d0)
     zfs_so_iba(:) = (0.d0,0.d0)
     !
     DO nk = 1, nks2
        DO ik = nk, nk+nks2, nks2
           current_spin_i = isk(ik)
           npw = ngk(ik)
           nocc_i = nbnd_occ(ik)
           !
           DO jk = nk, nk+nks2, nks2
              current_spin_j = isk(jk)
              zfs_so_ipol(:) = (0.d0,0.d0)
              !
              ! ... wavefunctions of ik, GIPAW projectors and <p|psi>
              CALL get_buffer( evc, nwordwfc, iunwfc, ik )
              CALL init_gipaw_2( npw, igk_k(1,ik), xk(1,ik), paw_vkb )
              paw_becp_ik(:,:) = (0.d0,0.d0)
              CALL calbec( npw, paw_vkb, evc, paw_becp_ik, nbnd )
              !
              ! ... first SO operator (direction ipol, spin of ik) on occupied states
              aux_hSO_evc(:,:) = (0.d0,0.d0)
              current_k = ik
              CALL zfs_so_h_psi( ik, current_spin_i, nocc_i, evc, aux_hSO_evc )
              IF ( zfs_so_sos_check > 0 ) chi_save(:,:) = aux_hSO_evc(:,:)
              !
              ! ... Green's function of the spin channel of jk
              g_hSO_evc(:,:) = (0.d0,0.d0)
              IF ( zfs_debug ) WRITE(stdout,'(5X,"Applying Green''s function: ik=",I5," jk=",I5)') ik, jk
              CALL zfs_greenfunction( ik, jk, aux_hSO_evc, g_hSO_evc, q0, lter, resid )
              !
              ! ... paw_vkb is still that of ik (= that of jk)
              CALL contract_so( g_hSO_evc, zfs_so_ipol )
              !
              ! ... spin-channel bookkeeping
              IF ( (ik == jk) .AND. (ik < nks2+1) ) zfs_so_iaa(:) = zfs_so_iaa(:) + zfs_so_ipol(:)
              IF ( (ik == jk) .AND. (ik > nks2) )   zfs_so_ibb(:) = zfs_so_ibb(:) + zfs_so_ipol(:)
              IF ( ik < jk ) zfs_so_iab(:) = zfs_so_iab(:) + zfs_so_ipol(:)
              IF ( ik > jk ) zfs_so_iba(:) = zfs_so_iba(:) + zfs_so_ipol(:)
              zfs_so_ipol_tot(:) = zfs_so_ipol_tot(:) + zfs_so_ipol(:)
              !
              chan = 'aa'
              IF ( ik == jk .AND. ik > nks2 ) chan = 'bb'
              IF ( ik < jk ) chan = 'ab'
              IF ( ik > jk ) chan = 'ba'
              IF ( zfs_debug ) THEN
                 WRITE(stdout,'(5X,"zfs_so_ipol for nk",I5,"  ",A2,"  xk=",3F10.5)') nk, chan, xk(:,nk)
                 WRITE(stdout,'(5X,"  Re:",3ES20.10)') DBLE(zfs_so_ipol)
                 WRITE(stdout,'(5X,"  Im:",3ES20.10)') AIMAG(zfs_so_ipol)
                 IF ( resid >= 0.d0 ) WRITE(stdout,'(5X,"  GF: iterations ",I4,"  relative residual ",ES10.3)') lter, resid
              ENDIF
              IF ( ionode .AND. zfs_debug ) WRITE(iunreg,'(I2,3I6,2X,A2,I6,ES11.3,6ES24.14)') ipol, nk, ik, jk, chan, &
                   lter, resid, DBLE(zfs_so_ipol), AIMAG(zfs_so_ipol)
              !
              ! ... validation: explicit sum over unoccupied states (debug builds)
              IF ( zfs_so_sos_check > 0 ) THEN
                 CALL zfs_so_sos_g( ik, jk, nocc_i, chi_save, g_hSO_evc, zfs_so_sos_check )
                 zfs_sos(:) = (0.d0,0.d0)
                 CALL get_buffer( evc, nwordwfc, iunwfc, ik )
                 CALL init_gipaw_2( npw, igk_k(1,ik), xk(1,ik), paw_vkb )
                 CALL contract_so( g_hSO_evc, zfs_sos )
                 WRITE(stdout,'(5X,"SOS-CHECK ipol=",I1," nk=",I4," ",A2," GF :",3ES20.10)') ipol, nk, chan, DBLE(zfs_so_ipol)
                 WRITE(stdout,'(5X,"SOS-CHECK ipol=",I1," nk=",I4," ",A2," SOS:",3ES20.10)') ipol, nk, chan, DBLE(zfs_sos)
                 IF ( ionode ) WRITE(iunreg,'("# SOS ",I2,I6,2X,A2,3ES24.14)') ipol, nk, chan, DBLE(zfs_sos)
              ENDIF
              !
           ENDDO  ! jk
        ENDDO  ! ik
     ENDDO  ! nk
     !
     ! ... row ipol of the tensors
     DO jpol = 1, 3
        zfs_so_aa(ipol,jpol)   = DBLE(zfs_so_iaa(jpol))
        zfs_so_bb(ipol,jpol)   = DBLE(zfs_so_ibb(jpol))
        zfs_so_ab(ipol,jpol)   = DBLE(zfs_so_iab(jpol))
        zfs_so_ba(ipol,jpol)   = DBLE(zfs_so_iba(jpol))
        zfs_so_full(ipol,jpol) = DBLE(zfs_so_ipol_tot(jpol))
        zfs_so_full_im(ipol,jpol) = AIMAG(zfs_so_ipol_tot(jpol))
     ENDDO
     !
     WRITE(stdout,'(7X,"Linear response, first SO operator along ",A1," ... done")') xyz(ipol)
     !
  ENDDO  ! ipol
  !
  DEALLOCATE( g_hSO_evc, aux_hSO_evc, paw_becp_ik )
  IF ( ALLOCATED(chi_save) ) DEALLOCATE( chi_save )
  !
  !=====================================================================
  ! output (line jpol lists T(ipol=1..3, jpol))
  !=====================================================================
  ! H_SO is in Ry (V in Ry), G in 1/Ha  =>  <H G H> = 4 E[Ha]; Ha -> cm^-1
  factor = Eh_to_cm / 4
  !
  ! ... spin-channel decomposition, raw total and diagnostics: high verbosity
  IF ( iverbosity > 20 ) THEN
     WRITE(stdout,'(/,5X,"Second-order SO energy by spin channel (cm^-1):")')
     WRITE(stdout,'(5X,''----- alpha-alpha -----'')')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_aa(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     WRITE(stdout,'(5X,''----- beta-beta -----'')')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_bb(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     WRITE(stdout,'(5X,''----- alpha-beta -----'')')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_ab(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     WRITE(stdout,'(5X,''----- beta-alpha -----'')')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_ba(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     !
     WRITE(stdout,'(/,5X,"Raw total SO energy tensor (before symmetrization), cm^-1:")')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_full(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     WRITE(stdout,'(/,5X,"Numerical diagnostics, raw SO energy tensor (before symmetrization), cm^-1:")')
     WRITE(stdout,'(7X,"Max. imaginary part     : ",ES12.4)') MAXVAL(ABS(zfs_so_full_im))*factor
  ENDIF
  !
  zfs_so_full_raw = zfs_so_full
  CALL symmatrix( zfs_so_full )
  !
  ! ... isotropic part (collective shift of all sublevels), removed below
  CALL principal_axis( zfs_so_full(:,:), dii, axis )
  trace = (dii(1) + dii(2) + dii(3)) * factor
  !
  IF ( iverbosity > 20 ) THEN
     WRITE(stdout,'(/,5X,"Symmetrized SO energy tensor (including isotropic part), cm^-1:")')
     DO jpol = 1, 3
        WRITE(stdout,1000) (zfs_so_full(ipol,jpol)*factor, ipol=1,3)
     ENDDO
     WRITE(stdout,'(7X,"Trace                   : ",F16.8)') trace
  ENDIF
  !
  IF ( ionode .AND. zfs_debug ) THEN
     WRITE(iunreg,'("# E tensor (cm^-1): channel, row ipol, columns jpol")')
     DO ipol = 1, 3
        WRITE(iunreg,'("aa ",3ES24.14)') zfs_so_aa(ipol,:)*factor
     ENDDO
     DO ipol = 1, 3
        WRITE(iunreg,'("bb ",3ES24.14)') zfs_so_bb(ipol,:)*factor
     ENDDO
     DO ipol = 1, 3
        WRITE(iunreg,'("ab ",3ES24.14)') zfs_so_ab(ipol,:)*factor
     ENDDO
     DO ipol = 1, 3
        WRITE(iunreg,'("ba ",3ES24.14)') zfs_so_ba(ipol,:)*factor
     ENDDO
     DO ipol = 1, 3
        WRITE(iunreg,'("raw ",3ES24.14)') zfs_so_full_raw(ipol,:)*factor
     ENDDO
     DO ipol = 1, 3
        WRITE(iunreg,'("sym ",3ES24.14)') zfs_so_full(ipol,:)*factor
     ENDDO
     WRITE(iunreg,'("principal ",3ES24.14)') dii(:)*factor - trace/3
     WRITE(iunreg,'("trace ",ES24.14)') trace
     CLOSE( iunreg )
  ENDIF
  !
  ! ... symmetrized SO energy tensor (cm^-1), returned to zfs_anisotropy
  e_so(:,:) = zfs_so_full(:,:) * factor
  !
  CALL zfs_so_cleanup
  CALL stop_clock('zfs_so')
  !
1000 FORMAT(5X,3(ES14.7,2X))
1001 FORMAT(5X,A,F14.8,4X,A,3F10.6,A)
  !
CONTAINS
  !
  !---------------------------------------------------------------------
  SUBROUTINE contract_so( g_psi, zfs )
    !---------------------------------------------------------------------
    !
    ! ... zfs(jpol) += sum_o wg_o < psi_o^ik | H_jpol^{SO, spin(jk)} | g_o >
    ! ... (PAW on-site + plane-wave parts)
    ! ... requires: evc = wavefunctions of ik, paw_vkb at ik, paw_becp_ik
    !
    IMPLICIT NONE
    COMPLEX(dp), INTENT(IN)    :: g_psi(npwx,nbnd)
    COMPLEX(dp), INTENT(INOUT) :: zfs(3)
    COMPLEX(dp), ALLOCATABLE :: paw_becp_hSO(:,:), psic_i(:), p_psic(:,:)
    COMPLEX(dp) :: bec_product, cc, ci, zloc(3)
    REAL(dp) :: s_weight, gk
    INTEGER :: ibnd, ijkb0, nt, na, ih, jh, ikb, jkb, nbs1, nbs2, l1, l2, m1, m2, lm1, lm2
    INTEGER :: jp, ig, i, ii, jj
    !
    ci = (0.d0,1.d0)
    !
    ALLOCATE( paw_becp_hSO(paw_nkb,nbnd) )
    paw_becp_hSO(:,:) = (0.d0,0.d0)
    CALL calbec( npw, paw_vkb, g_psi, paw_becp_hSO, nocc_i )
    !
    s_weight = -1
    IF ( current_spin_j == 2 ) s_weight = 1
    !
    ! ... nonlocal (PAW) part
    DO ibnd = 1, nocc_i
       ijkb0 = 0
       DO nt = 1, ntyp
          DO na = 1, nat
             IF ( ityp(na) /= nt ) CYCLE
                DO ih = 1, paw_recon(nt)%paw_nh
                   ikb = ijkb0 + ih
                   nbs1 = paw_recon(nt)%paw_indv(ih); l1 = paw_recon(nt)%paw_nhtol(ih)
                   m1 = paw_recon(nt)%paw_nhtom(ih); lm1 = m1 + l1**2
                   DO jh = 1, paw_recon(nt)%paw_nh
                      jkb = ijkb0 + jh
                      nbs2 = paw_recon(nt)%paw_indv(jh); l2 = paw_recon(nt)%paw_nhtol(jh)
                      m2 = paw_recon(nt)%paw_nhtom(jh); lm2 = m2 + l2**2
                      IF ( l1 /= l2 ) CYCLE
                      IF ( l1 == 0 ) CYCLE
                      bec_product = CONJG(paw_becp_ik(ikb,ibnd)) * paw_becp_hSO(jkb,ibnd)
                      cc = bec_product * rint_so(nbs1,nbs2,nt) &
                           * wg(ibnd,ik) * s_weight * ci * a2gp8
                      zfs(1) = zfs(1) + cc * lx(lm1,lm2)
                      zfs(2) = zfs(2) + cc * ly(lm1,lm2)
                      zfs(3) = zfs(3) + cc * lz(lm1,lm2)
                   ENDDO
                ENDDO
             ijkb0 = ijkb0 + paw_recon(nt)%paw_nh
          ENDDO
       ENDDO
    ENDDO
    DEALLOCATE( paw_becp_hSO )
    !
    ! ... smooth ("local") part
    !
    ALLOCATE( psic_i(dffts%nnr), p_psic(dffts%nnr,3) )
    zloc(:) = (0.d0,0.d0)
    DO ibnd = 1, nocc_i
       p_psic(:,:) = (0.d0,0.d0)
       DO jp = 1, 3
          DO ig = 1, npw
             gk = xk(jp,ik) + g(jp,igk_k(ig,ik))
             p_psic(dffts%nl(igk_k(ig,ik)),jp) = gk * tpiba * g_psi(ig,ibnd)
          ENDDO
          CALL invfft( 'Wave', p_psic(:,jp), dffts )
       ENDDO
       DO jp = 1, 3
          ii = ind_so(1,jp)
          jj = ind_so(2,jp)
          psic_i(:) = (0.d0,0.d0)
          DO i = 1, dffts%nnr
             psic_i(i) = psic_i(i) - s_weight * a2gp8 * &
                       ( dvrs(i,current_spin_j,ii)*p_psic(i,jj) - &
                         dvrs(i,current_spin_j,jj)*p_psic(i,ii) )
          ENDDO
          CALL fwfft( 'Wave', psic_i, dffts )
          DO ig = 1, npw
             zloc(jp) = zloc(jp) + wg(ibnd,ik) * &
                        CONJG(evc(ig,ibnd)) * psic_i(dffts%nl(igk_k(ig,ik)))
          ENDDO
       ENDDO
    ENDDO
    CALL mp_sum( zloc, intra_pool_comm )
    zfs(:) = zfs(:) + zloc(:)
    DEALLOCATE( psic_i, p_psic )
    !
  END SUBROUTINE contract_so
  !
  !---------------------------------------------------------------------
  SUBROUTINE write_radial_integrals( iun )
    !---------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: iun
    INTEGER :: nt, il1, il2
    DO nt = 1, ntyp
       DO il1 = 1, paw_recon(nt)%paw_nbeta
          DO il2 = 1, paw_recon(nt)%paw_nbeta
             IF ( paw_recon(nt)%psphi(il1)%label%l /= paw_recon(nt)%psphi(il2)%label%l ) CYCLE
             IF ( paw_recon(nt)%psphi(il1)%label%l == 0 ) CYCLE
             WRITE(iun,'("# rint ",3I3,ES24.14)') nt, il1, il2, &
                  rint_so(il1,il2,nt)
          ENDDO
       ENDDO
    ENDDO
  END SUBROUTINE write_radial_integrals
  !
END SUBROUTINE zfs_so_PK

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
SUBROUTINE zfs_so_sos_g( ik, jk, nocc_i, chi, g_sos, mode )
  !-----------------------------------------------------------------------
  !
  ! ... VALIDATION ONLY (debug builds, so_sos_check > 0).
  ! ... Green's function by explicit sum over unoccupied states of jk:
  ! ...
  ! ...   g_o = sum_{e unocc(jk)} |e> <e|chi_o> / (e_o(ik) - e_e(jk))   [1/Ha]
  ! ...
  ! ... mode 1: unoccupied bands present in the wavefunction file (truncated)
  ! ... mode 2: all eigenstates of the scalar H_jk in the full plane-wave basis
  ! ...         (dense diagonalization; serial only, small systems only)
  ! ... Also prints a Hermiticity test of the SO operator.
  !
  USE kinds,          ONLY : dp
  USE io_global,      ONLY : stdout
  USE wvfct,          ONLY : nbnd, npwx, et, g2kin, current_k
  USE klist,          ONLY : xk, ngk, igk_k
  USE lsda_mod,       ONLY : current_spin, isk
  USE gvect,          ONLY : g
  USE cell_base,      ONLY : tpiba
  USE uspp,           ONLY : nkb, vkb
  USE uspp_init,      ONLY : init_us_2
  USE becmod,         ONLY : becp, allocate_bec_type, deallocate_bec_type
  USE io_files,       ONLY : nwordwfc, iunwfc
  USE buffers,        ONLY : get_buffer
  USE mp,             ONLY : mp_sum
  USE mp_pools,       ONLY : intra_pool_comm, nproc_pool
  USE gipaw_module,   ONLY : nbnd_occ
  USE paw_gipaw,      ONLY : paw_vkb
  USE zfs_so_module,  ONLY : zfs_so_h_psi
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ik, jk, nocc_i, mode
  COMPLEX(dp), INTENT(IN)  :: chi(npwx,nbnd)
  COMPLEX(dp), INTENT(OUT) :: g_sos(npwx,nbnd)
  !
  COMPLEX(dp), ALLOCATABLE :: evec(:,:), a(:,:), hmat(:,:), psi(:,:), hpsi(:,:), work(:)
  COMPLEX(dp), ALLOCATABLE :: wfc(:,:), owfc(:,:), m(:,:)
  REAL(dp), ALLOCATABLE :: eval(:), rwork(:)
  INTEGER :: npw, nocc_j, ne, ie, io, ig, ib, nb, lwork, info, i, nh
  REAL(dp) :: gk(3), dmax, emax_diff
  REAL(dp), PARAMETER :: ryd_to_hartree = 0.5d0
  !
  npw = ngk(jk)
  nocc_j = nbnd_occ(jk)
  g_sos(:,:) = (0.d0,0.d0)
  !
  IF ( mode == 1 ) THEN
     ALLOCATE( evec(npwx,nbnd), eval(nbnd) )
     CALL get_buffer( evec, nwordwfc, iunwfc, jk )
     eval(:) = et(:,jk)
     ne = nbnd
  ELSE
     IF ( nproc_pool > 1 ) CALL errore('zfs_so_sos_g', 'so_sos_check=2 only in serial', 1)
     ! ... dense H_jk in the plane-wave basis
     current_k = jk
     current_spin = isk(jk)
     DO ig = 1, npw
        gk(:) = (xk(:,jk) + g(:,igk_k(ig,jk))) * tpiba
        g2kin(ig) = SUM(gk(:)**2)
     ENDDO
     CALL init_us_2( npw, igk_k(1,jk), xk(1,jk), vkb )
     ALLOCATE( hmat(npw,npw) )
     nb = 64
     ALLOCATE( psi(npwx,nb), hpsi(npwx,nb) )
     CALL allocate_bec_type( nkb, nb, becp )
     DO ib = 1, npw, nb
        nh = MIN(nb, npw-ib+1)
        psi(:,:) = (0.d0,0.d0)
        DO i = 1, nh
           psi(ib+i-1,i) = (1.d0,0.d0)
        ENDDO
        CALL h_psi( npwx, npw, nh, psi, hpsi )
        hmat(:,ib:ib+nh-1) = hpsi(1:npw,1:nh)
     ENDDO
     CALL deallocate_bec_type( becp )
     DEALLOCATE( psi, hpsi )
     hmat = 0.5d0*( hmat + CONJG(TRANSPOSE(hmat)) )
     ALLOCATE( eval(npw), rwork(3*npw), work(1) )
     CALL zheev( 'V', 'U', npw, hmat, npw, eval, work, -1, rwork, info )
     lwork = INT(DBLE(work(1)))
     DEALLOCATE( work ); ALLOCATE( work(lwork) )
     CALL zheev( 'V', 'U', npw, hmat, npw, eval, work, lwork, rwork, info )
     IF ( info /= 0 ) CALL errore('zfs_so_sos_g', 'zheev failed', info)
     DEALLOCATE( work, rwork )
     ALLOCATE( evec(npwx,npw) )
     evec(:,:) = (0.d0,0.d0)
     evec(1:npw,1:npw) = hmat(1:npw,1:npw)
     DEALLOCATE( hmat )
     ne = npw
     emax_diff = MAXVAL( ABS(eval(1:nocc_j) - et(1:nocc_j,jk)) )
     WRITE(stdout,'(5X,"SOS-CHECK dense H(jk=",I4,"): npw=",I6,"  max|e_dense - e_scf| (occ) =",ES10.3," Ry")') &
          jk, npw, emax_diff
  ENDIF
  !
  ! ... a(e,o) = <e|chi_o>, e unoccupied of jk
  ALLOCATE( a(ne,nocc_i) )
  a(:,:) = (0.d0,0.d0)
  CALL zgemm( 'C', 'N', ne-nocc_j, nocc_i, npw, (1.d0,0.d0), evec(1,nocc_j+1), npwx, &
              chi, npwx, (0.d0,0.d0), a(nocc_j+1,1), ne )
  CALL mp_sum( a, intra_pool_comm )
  DO io = 1, nocc_i
     DO ie = nocc_j+1, ne
        a(ie,io) = a(ie,io) / ( (et(io,ik) - eval(ie)) * ryd_to_hartree )
     ENDDO
  ENDDO
  CALL zgemm( 'N', 'N', npw, nocc_i, ne-nocc_j, (1.d0,0.d0), evec(1,nocc_j+1), npwx, &
              a(nocc_j+1,1), ne, (0.d0,0.d0), g_sos, npwx )
  DEALLOCATE( a, evec, eval )
  !
  ! ... Hermiticity of H_SO on the first bands of ik: max |M - M^H|, M_ab = <phi_a|H_SO phi_b>
  nh = MIN(nbnd, 10)
  ALLOCATE( wfc(npwx,nbnd), owfc(npwx,nbnd), m(nh,nh) )
  CALL get_buffer( wfc, nwordwfc, iunwfc, ik )
  CALL init_gipaw_2( ngk(ik), igk_k(1,ik), xk(1,ik), paw_vkb )
  current_k = ik
  CALL zfs_so_h_psi( ik, isk(ik), nh, wfc, owfc )
  CALL zgemm( 'C', 'N', nh, nh, ngk(ik), (1.d0,0.d0), wfc, npwx, owfc, npwx, (0.d0,0.d0), m, nh )
  CALL mp_sum( m, intra_pool_comm )
  dmax = MAXVAL( ABS( m - CONJG(TRANSPOSE(m)) ) )
  WRITE(stdout,'(5X,"SOS-CHECK hermiticity of H_SO (ik=",I4,", ",I3," bands): max|M-M^H| =",ES10.3,"  max|M| =",ES10.3)') &
       ik, nh, dmax, MAXVAL(ABS(m))
  DO io = 1, MIN(nh,5)
     WRITE(stdout,'(5X,"SOS-CHECK M_row",I2," ik=",I4,5(2X,2ES13.5))') io, ik, (m(io,ie), ie=1,MIN(nh,5))
  ENDDO
  DEALLOCATE( wfc, owfc, m )
  !
END SUBROUTINE zfs_so_sos_g
