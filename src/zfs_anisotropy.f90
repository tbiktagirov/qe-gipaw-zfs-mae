!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
SUBROUTINE zfs_anisotropy
  !-----------------------------------------------------------------------
  !
  ! ... Magnetic anisotropy / zero-field splitting (job = 'zfs' | 'mae').
  ! ...
  ! ... Dispatcher for the two independent kernels:
  ! ...   spin-spin (dipolar) : zfs       [Biktagirov, Schmidt, Gerstmann,
  ! ...                                    PRB 97, 115135 (2018)]
  ! ...   spin-orbit          : zfs_so_PK [Biktagirov, Gerstmann,
  ! ...                                    PRR 2, 023071 (2020)]
  ! ... selected by contributions = 'all' | 'dipolar' | 'spin-orbit'.
  ! ... job = 'zfs' and job = 'mae' run the same calculation. 'zfs' reports the
  ! ... MAE and D tensors (S-dependent conversion); 'mae' reports the MAE
  ! ... (anisotropy energy) tensors only, with no S-dependent factor.
  ! ...
  ! ... Each kernel prints its own block and returns its energy tensor of
  ! ... the spin-polarized determinant (cm^-1). The summary combines them:
  ! ...   MAE_tot = MAE_SS + E_SO                       (traceless parts)
  ! ...   D_tot   = MAE_SS / [S(S-1/2)] + E_SO / S^2    (integer S)
  ! ...           = MAE_SS / [S(S-1/2)] + E_SO / (S^2-1/4)  (half-integer S)
  ! ... i.e. each contribution is converted with the factor of its own
  ! ... formalism; no single factor is applied to the summed MAE tensor.
  !
  USE kinds,          ONLY : dp
  USE io_global,      ONLY : stdout
  USE klist,          ONLY : nks, nkstot, xk, lgauss, nelup, neldw, &
                             two_fermi_energies, tot_magnetization
  USE lsda_mod,       ONLY : nspin, isk
  USE uspp,           ONLY : okvan
  USE mp_pools,       ONLY : npool
  USE mp_bands,       ONLY : nbgrp
  USE mp_images,      ONLY : nimage
  USE fft_base,       ONLY : dffts
  USE gipaw_module,   ONLY : job, contributions, ss_cache_mode, nbnd_occ
  USE wvfct,          ONLY : nbnd, et
  USE constants,      ONLY : rytoev
  USE ions_base,      ONLY : ntyp => nsp, atm
  USE paw_gipaw,      ONLY : paw_recon
  USE mp,             ONLY : mp_max
  USE mp_world,       ONLY : world_comm
  USE zfs_output_module, ONLY : zfs_print_tensor, zfs_principal, zfs_print_principal, &
                                zfs_print_mae_classification, zfs_print_mae_oneline
  USE gipaw_module,   ONLY : iverbosity
  !
  IMPLICIT NONE
  REAL(dp), EXTERNAL :: get_clock
  REAL(dp) :: t_ss, t_so
  !
  INTERFACE
     SUBROUTINE zfs( mae_ss )
       USE kinds, ONLY : dp
       REAL(dp), INTENT(OUT) :: mae_ss(3,3)
     END SUBROUTINE zfs
     SUBROUTINE zfs_so_PK( e_so )
       USE kinds, ONLY : dp
       REAL(dp), INTENT(OUT) :: e_so(3,3)
     END SUBROUTINE zfs_so_PK
  END INTERFACE
  !
  LOGICAL  :: do_ss, do_so, s_defined, so_skipped
  ! ... smallest SO energy denominators per channel (diagnostic only)
  REAL(dp), PARAMETER :: gap_soft = 0.1d0, gap_hard = 1.d-3   ! eV
  REAL(dp) :: gap_min(4)
  INTEGER  :: gap_level
  ! ... principal-axis output
  REAL(dp) :: v(3), ax(3,3)
  INTEGER  :: ndeg, iuniq
  CHARACTER(len=10) :: which
  REAL(dp) :: mae_ss(3,3), e_so(3,3)
  REAL(dp) :: mae_tot(3,3), d_ss(3,3), d_so(3,3), d_tot(3,3)
  REAL(dp) :: trace_so, spin_s, f_ss, f_so
  INTEGER  :: nk, nks2, i
  !
  so_skipped = .false.
  gap_level = 0
  !
  CALL start_clock('zfs_anis')
  !
  do_ss = ( trim(contributions) == 'all' .or. trim(contributions) == 'dipolar' )
  do_so = ( trim(contributions) == 'all' .or. trim(contributions) == 'spin-orbit' )
  IF ( .not. (do_ss .or. do_so) ) &
     CALL errore('zfs_anisotropy', 'invalid contributions: '//trim(contributions), 1)
  !
  ! ... prerequisites shared by both kernels, checked before any kernel runs
  ! ... (each kernel keeps its own checks)
  IF ( nspin /= 2 ) CALL errore('zfs_anisotropy', 'ZFS/MAE requires nspin = 2 (LSDA)', 1)
  IF ( npool > 1 .OR. nks /= nkstot ) &
     CALL errore('zfs_anisotropy', 'ZFS/MAE: k-point pools (-nk > 1) are not supported', 1)
  IF ( nbgrp > 1 ) CALL errore('zfs_anisotropy', 'ZFS/MAE: band groups are not supported', 1)
  IF ( nimage > 1 ) CALL errore('zfs_anisotropy', 'ZFS/MAE: images (-ni > 1) are not supported', 1)
  IF ( dffts%has_task_groups ) &
     CALL errore('zfs_anisotropy', 'ZFS/MAE: task groups (-nt > 1) are not supported', 1)
  IF ( nks < 2 .OR. MOD(nks,2) /= 0 ) &
     CALL errore('zfs_anisotropy', 'ZFS/MAE: paired spin-up/spin-down k-points required', 1)
  nks2 = nks/2
  DO nk = 1, nks2
     IF ( isk(nk) /= 1 .OR. isk(nk+nks2) /= 2 .OR. &
          MAXVAL(ABS(xk(:,nk)-xk(:,nk+nks2))) > 1.d-10 ) &
        CALL errore('zfs_anisotropy', 'unexpected LSDA k-point ordering', nk)
  ENDDO
  ! ... spin from the occupations (as in the spin-orbit kernel)
  spin_s = 0.5d0 * ABS(nelup - neldw)
  IF ( .NOT. two_fermi_energies ) spin_s = 0.5d0 * ABS(tot_magnetization)
  s_defined = ( .not. lgauss )
  !
  ! ... spin-orbit only
  IF ( do_so .and. s_defined .and. spin_s < 0.25d0 ) THEN
     IF ( trim(contributions) == 'spin-orbit' ) CALL errore('zfs_anisotropy', &
        'spin-orbit contribution is not defined for S = 0', 1)
     do_so = .false.
     so_skipped = .true.
  ENDIF
  IF ( do_so ) THEN
     IF ( okvan ) CALL errore('zfs_anisotropy', &
        'spin-orbit contribution: only norm-conserving pseudopotentials '// &
        '(use contributions=''dipolar'' for the spin-spin part alone)', 1)
     IF ( lgauss ) CALL errore('zfs_anisotropy', &
        'spin-orbit contribution: only insulating (fixed) occupations '// &
        '(use contributions=''dipolar'' for the spin-spin part alone)', 1)
  ENDIF
  !
  WRITE(stdout,'(/,5X,"Magnetic anisotropy / zero-field splitting (job = ''",A,"'')")') trim(job)
  WRITE(stdout,'(7X,"Contributions           : ",A)') trim(contributions)
  IF ( so_skipped ) THEN
     WRITE(stdout,'(5X,"Note: S = 0 - spin-orbit contribution skipped (not defined for S = 0).")')
     WRITE(stdout,'(5X,"      Spin-spin anisotropy energy tensor computed without conversion")')
     WRITE(stdout,'(5X,"      to ZFS parameters.")')
  ENDIF
  IF ( .not. do_ss .and. trim(ss_cache_mode) /= 'full' ) &
     WRITE(stdout,'(5X,"Note: ss_cache_mode is ignored (spin-spin part not selected)")')
  !
  ! ... citations for the contributions actually computed
  WRITE(stdout,'(/,5X,"Please cite when using these results:")')
  IF ( do_ss ) WRITE(stdout,'(7X,"Spin-spin contribution : T. Biktagirov, W.G. Schmidt, U. Gerstmann, PRB 97, 115135 (2018)")')
  IF ( do_so ) WRITE(stdout,'(7X,"Spin-orbit contribution: T. Biktagirov, U. Gerstmann, PRR 2, 023071 (2020)")')
  !
  mae_ss = 0.d0
  e_so   = 0.d0
  !
  IF ( do_ss ) THEN
     WRITE(stdout,'(/,5X,"--------------------------------")')
     WRITE(stdout,'(5X,"Spin-spin (dipolar) contribution")')
     WRITE(stdout,'(5X,"--------------------------------")')
     ! ... species without GIPAW reconstruction data: no PAW on-site correction
     DO i = 1, ntyp
        IF ( paw_recon(i)%paw_nbeta == 0 ) THEN
           WRITE(stdout,'(5X,"WARNING: Missing GIPAW reconstruction data for species ",A,".")') trim(atm(i))
           WRITE(stdout,'(5X,"         Its PAW on-site spin-spin correction is not included.")')
           WRITE(stdout,'(5X,"         Spin-spin and combined SS+SO results may be incomplete.")')
        ENDIF
     ENDDO
     CALL zfs( mae_ss )
  ENDIF
  !
  IF ( do_so ) THEN
     WRITE(stdout,'(/,5X,"-----------------------")')
     WRITE(stdout,'(5X,"Spin-orbit contribution")')
     WRITE(stdout,'(5X,"-----------------------")')
     CALL so_configuration()
     CALL so_denominator_check()
     CALL zfs_so_PK( e_so )
  ENDIF
  !
  ! ... wall-clock time of each executed contribution, from the QE clocks of
  ! ... the SS ('zfs') and SO ('zfs_so') drivers; maximum over MPI ranks
  WRITE(stdout,'(/,5X,"Wall-clock time (maximum over MPI ranks):")')
  IF ( do_ss ) THEN
     t_ss = get_clock('zfs');    CALL mp_max( t_ss, world_comm )
     WRITE(stdout,'(7X,"Spin-spin contribution  : ",A)') trim(fmt_time(t_ss))
  ENDIF
  IF ( do_so ) THEN
     t_so = get_clock('zfs_so'); CALL mp_max( t_so, world_comm )
     WRITE(stdout,'(7X,"Spin-orbit contribution : ",A)') trim(fmt_time(t_so))
  ENDIF
  !
  ! ... traceless energy tensors; the SO isotropic part is reported separately
  trace_so = e_so(1,1) + e_so(2,2) + e_so(3,3)
  DO i = 1, 3
     e_so(i,i) = e_so(i,i) - trace_so/3.d0
  ENDDO
  mae_tot = mae_ss + e_so
  !
  ! ======================================================================
  ! summary (authoritative physical results)
  ! ======================================================================
  IF ( do_ss .and. do_so ) THEN
     which = 'total'
  ELSEIF ( do_ss ) THEN
     which = 'spin-spin'
  ELSE
     which = 'spin-orbit'
  ENDIF
  !
  IF ( trim(job) == 'mae' ) THEN
     WRITE(stdout,'(//,5X,"-----------------------------------")')
     WRITE(stdout,'(5X,"Magnetic anisotropy energy: summary")')
     WRITE(stdout,'(5X,"-----------------------------------")')
  ELSE
     WRITE(stdout,'(//,5X,"-----------------------------------------------------")')
     WRITE(stdout,'(5X,"Magnetic anisotropy and zero-field splitting: summary")')
     WRITE(stdout,'(5X,"-----------------------------------------------------")')
  ENDIF
  WRITE(stdout,'(7X,"All tensors in cm^-1, Cartesian frame, traceless")')
  !
  ! ... magnetic anisotropy energy of the spin-polarized state
  IF ( do_so .and. gap_level == 2 ) CALL invalid_so_warning()
  WRITE(stdout,'(/,5X,"Magnetic anisotropy energy (MAE)")')
  IF ( do_ss ) CALL zfs_print_tensor('----- MAE, spin-spin -----', mae_ss)
  IF ( do_so ) THEN
     CALL zfs_print_tensor('----- MAE, spin-orbit (traceless) -----', e_so)
     WRITE(stdout,'(5X,"(spin-orbit isotropic part removed: trace = ",ES14.7," cm^-1)")') trace_so
     WRITE(stdout,*)
  ENDIF
  IF ( do_ss .and. do_so ) CALL zfs_print_tensor('----- MAE, total -----', mae_tot)
  !
  ! ... principal axes and easy directions of each contribution (both computed):
  ! ... one line each at low verbosity, full blocks at medium and high
  IF ( do_ss .and. do_so ) THEN
     IF ( iverbosity > 10 ) THEN
        CALL zfs_principal( mae_ss, v, ax, ndeg, iuniq )
        WRITE(stdout,'(5X,"Principal values and axes of the spin-spin MAE tensor, cm^-1:")')
        CALL zfs_print_principal( v, ax, ndeg, iuniq, (/'MAE_1','MAE_2','MAE_3'/), 'F12.6', &
                                  no_plane=.true. )
        CALL zfs_print_mae_classification( v, ax, ndeg, iuniq )
        CALL zfs_principal( e_so, v, ax, ndeg, iuniq )
        WRITE(stdout,'(/,5X,"Principal values and axes of the spin-orbit MAE tensor, cm^-1:")')
        CALL zfs_print_principal( v, ax, ndeg, iuniq, (/'MAE_1','MAE_2','MAE_3'/), 'F12.6', &
                                  no_plane=.true. )
        CALL zfs_print_mae_classification( v, ax, ndeg, iuniq )
        WRITE(stdout,*)
     ELSE
        WRITE(stdout,'(5X,"Easy directions of the individual contributions:")')
        CALL zfs_principal( mae_ss, v, ax, ndeg, iuniq )
        CALL zfs_print_mae_oneline( 'Spin-spin ', v, ax, ndeg, iuniq )
        CALL zfs_principal( e_so, v, ax, ndeg, iuniq )
        CALL zfs_print_mae_oneline( 'Spin-orbit', v, ax, ndeg, iuniq )
        WRITE(stdout,*)
     ENDIF
  ENDIF
  CALL zfs_principal( mae_tot, v, ax, ndeg, iuniq )
  WRITE(stdout,'(5X,"Principal values and axes of the ",A," MAE tensor, cm^-1:")') trim(which)
  CALL zfs_print_principal( v, ax, ndeg, iuniq, (/'MAE_1','MAE_2','MAE_3'/), 'F12.6', &
                            no_plane=.true. )
  CALL zfs_print_mae_classification( v, ax, ndeg, iuniq )
  !
  ! ... zero-field splitting: each contribution with the S-factor of its formalism
  IF ( trim(job) == 'mae' ) THEN
     ! job = 'mae': anisotropy energies only, no S-dependent conversion
  ELSEIF ( s_defined .and. spin_s > 0.75d0 ) THEN
     f_ss = 1.d0 / ( spin_s*(spin_s - 0.5d0) )
     IF ( ABS(spin_s - NINT(spin_s)) < 1.d-6 ) THEN
        f_so = 1.d0 / spin_s**2
     ELSE
        f_so = 1.d0 / (spin_s**2 - 0.25d0)
     ENDIF
     d_ss  = f_ss * mae_ss
     d_so  = f_so * e_so
     d_tot = 0.d0
     IF ( do_ss ) d_tot = d_tot + d_ss
     IF ( do_so ) d_tot = d_tot + d_so
     !
     WRITE(stdout,*)
     IF ( do_so .and. gap_level == 2 ) CALL invalid_so_warning()
     WRITE(stdout,'(/,5X,"Zero-field splitting (ZFS)")')
     IF ( do_ss ) WRITE(stdout,'(7X,"D_SS = MAE_SS / [S(S-1/2)]")')
     IF ( do_so .and. ABS(spin_s - NINT(spin_s)) < 1.d-6 ) &
        WRITE(stdout,'(7X,"D_SO = MAE_SO / S^2            (integer S)")')
     IF ( do_so .and. ABS(spin_s - NINT(spin_s)) >= 1.d-6 ) &
        WRITE(stdout,'(7X,"D_SO = MAE_SO / (S^2 - 1/4)    (half-integer S)")')
     IF ( do_ss .and. do_so ) WRITE(stdout,'(7X,"D_total = D_SS + D_SO")')
     WRITE(stdout,'(/,7X,"S = ",F5.2,"  (from the occupations)")') spin_s
     WRITE(stdout,*)
     IF ( do_ss ) CALL zfs_print_tensor('----- ZFS, spin-spin -----', d_ss)
     IF ( do_so ) CALL zfs_print_tensor('----- ZFS, spin-orbit -----', d_so)
     IF ( do_ss .and. do_so ) CALL zfs_print_tensor('----- ZFS, total -----', d_tot)
     CALL print_d_parameters( d_tot )
  ELSEIF ( .not. s_defined ) THEN
     WRITE(stdout,'(//,5X,"S not defined (smearing): ZFS not reported")')
  ELSEIF ( ABS(spin_s - 0.5d0) < 1.d-6 ) THEN
     WRITE(stdout,'(//,5X,"S = 1/2 (Kramers doublet): no zero-field splitting, D not defined.")')
     WRITE(stdout,'(5X,"Anisotropy energy tensors computed without conversion to ZFS parameters;")')
     WRITE(stdout,'(5X,"they do not represent an observable splitting.")')
  ELSE
     WRITE(stdout,'(//,5X,"S = ",F5.2,"  (from the occupations): ZFS is not defined for S < 1.")') spin_s
     WRITE(stdout,'(5X,"Anisotropy energy tensors computed without conversion to ZFS parameters.")')
  ENDIF
  WRITE(stdout,*)
  !
  CALL stop_clock('zfs_anis')
  !
1000 FORMAT(5X,3(ES14.7,2X))
  !
CONTAINS
  !
  !---------------------------------------------------------------------
  FUNCTION fmt_time( t ) RESULT( str )
    !---------------------------------------------------------------------
    ! human-readable wall-clock time: '12.34 s', '3 min 05 s', '2 h 07 min'
    REAL(dp), INTENT(IN) :: t
    CHARACTER(len=24) :: str
    INTEGER :: h, m
    IF ( t < 60.d0 ) THEN
       WRITE(str,'(F11.2," s")') t
    ELSEIF ( t < 3600.d0 ) THEN
       m = INT(t/60.d0)
       WRITE(str,'(I5," min ",I2.2," s")') m, MIN( INT(t - 60.d0*m), 59 )
    ELSE
       h = INT(t/3600.d0)
       m = INT((t - 3600.d0*h)/60.d0)
       WRITE(str,'(I5," h ",I2.2," min")') h, m
    ENDIF
  END FUNCTION fmt_time
  !
  !---------------------------------------------------------------------
  SUBROUTINE invalid_so_warning()
    !---------------------------------------------------------------------
    ! printed before summary results that contain an SO contribution when an
    ! SO energy denominator is degenerate or negative (gap_level = 2)
    CHARACTER(len=7) :: q
    q = 'MAE/ZFS'
    IF ( trim(job) == 'mae' ) q = 'MAE'
    WRITE(stdout,'(/,5X,"WARNING: Second-order SO perturbation theory is not applicable.")')
    IF ( do_ss ) THEN
       WRITE(stdout,'(5X,"         Spin-orbit and total ",A," values below include an invalid SO")') trim(q)
       WRITE(stdout,'(5X,"         contribution and are for diagnostic purposes only.")')
    ELSE
       WRITE(stdout,'(5X,"         Spin-orbit ",A," values below are for diagnostic purposes only.")') trim(q)
    ENDIF
  END SUBROUTINE invalid_so_warning
  !
  !---------------------------------------------------------------------
  SUBROUTINE so_configuration()
    !---------------------------------------------------------------------
    ! description of the SO operator applied
    WRITE(stdout,'(7X,"SO operator                : Pauli, plane-wave + PAW on-site terms")')
  END SUBROUTINE so_configuration
  !
  !---------------------------------------------------------------------
  SUBROUTINE so_denominator_check()
    !---------------------------------------------------------------------
    ! Smallest direct denominator eps_u(s',k) - eps_o(s,k) per SO channel
    ! s -> s' (a->a, b->b, a->b, b->a), over k-points. Diagnostic only:
    ! warns for small (< gap_soft), degenerate (< gap_hard) or negative
    ! (non-aufbau) denominators; does not change the calculation.
    CHARACTER(len=11), PARAMETER :: chname(4) = (/ 'alpha-alpha', 'beta-beta  ', 'alpha-beta ', 'beta-alpha ' /)
    INTEGER :: ich, ik, jk, nk
    REAL(dp) :: dmin
    gap_min = HUGE(1.d0)
    DO nk = 1, nks2
       DO ich = 1, 4
          SELECT CASE (ich)
             CASE (1); ik = nk;      jk = nk
             CASE (2); ik = nk+nks2; jk = nk+nks2
             CASE (3); ik = nk;      jk = nk+nks2
             CASE (4); ik = nk+nks2; jk = nk
          END SELECT
          IF ( nbnd_occ(ik) < 1 .OR. nbnd_occ(jk) >= nbnd ) CYCLE
          dmin = ( et(nbnd_occ(jk)+1,jk) - et(nbnd_occ(ik),ik) ) * rytoev
          gap_min(ich) = MIN(gap_min(ich), dmin)
       ENDDO
    ENDDO
    DO ich = 1, 4
       IF ( gap_min(ich) == HUGE(1.d0) ) CYCLE
       IF ( gap_min(ich) < gap_hard ) THEN
          WRITE(stdout,'(5X,"WARNING: SO channel ",A,": smallest energy denominator ",F10.6, &
             &" eV (degenerate or non-aufbau levels):")') trim(chname(ich)), gap_min(ich)
          WRITE(stdout,'(5X,"         second-order spin-orbit perturbation theory is not applicable")')
          gap_level = 2
       ELSEIF ( gap_min(ich) < gap_soft ) THEN
          WRITE(stdout,'(5X,"WARNING: SO channel ",A,": small energy denominator ",F10.6, &
             &" eV: second-order SO may be unreliable")') trim(chname(ich)), gap_min(ich)
          gap_level = MAX(gap_level, 1)
       ENDIF
    ENDDO
  END SUBROUTINE so_denominator_check
  !
  !---------------------------------------------------------------------
  SUBROUTINE print_d_parameters( t )
    !---------------------------------------------------------------------
    ! principal values/axes and D, E of the total D tensor (0 <= E/D < 1/3)
    REAL(dp), INTENT(IN) :: t(3,3)
    REAL(dp) :: v(3), ax(3,3), dval, eval
    INTEGER :: a, b, c, nd, iu
    LOGICAL :: found
    CALL zfs_principal( t, v, ax, nd, iu )
    WRITE(stdout,'(5X,"Principal values and axes of the ",A," ZFS tensor, cm^-1:")') trim(which)
    CALL zfs_print_principal( v, ax, nd, iu, (/'Dxx','Dyy','Dzz'/), 'F12.6', no_plane=.true. )
    WRITE(stdout,*)
    IF ( nd == 3 ) THEN
       ! isotropic within tolerance: D = E = 0, E/D undefined
       WRITE(stdout,'(5X,"D and E parameters of the ",A," ZFS tensor:")') trim(which)
       WRITE(stdout,1002) 'D   =', 0.d0, ' cm^-1'
       WRITE(stdout,1002) 'E   =', 0.d0, ' cm^-1'
       WRITE(stdout,'(7X,"E/D undefined (isotropic within tolerance)")')
       RETURN
    ENDIF
    found = .false.
    DO a = 1, 3
       DO b = 1, 3
          IF ( b == a ) CYCLE
          DO c = 1, 3
             IF ( c == a .or. c == b ) CYCLE
             dval = v(a) - 0.5d0*(v(b)+v(c))
             eval = 0.5d0*(v(c)-v(b))
             IF ( ABS(dval) <= TINY(dval) ) CYCLE
             IF ( eval/dval < 1.d0/3.d0 .and. eval/dval >= 0.d0 .and. .not. found ) THEN
                WRITE(stdout,'(5X,"D and E parameters of the ",A," ZFS tensor (0 =< E/D =< 1/3):")') trim(which)
                WRITE(stdout,1002) 'D   =', dval, ' cm^-1'
                WRITE(stdout,1002) 'E   =', eval, ' cm^-1'
                WRITE(stdout,1002) 'E/D =', eval/dval, ' '
                found = .true.
             ENDIF
          ENDDO
       ENDDO
    ENDDO
    IF ( .not. found ) &
       WRITE(stdout,'(5X,"D/E parameters not uniquely determined (degenerate or rhombic limit).")')
    WRITE(stdout,*)
1001 FORMAT(5X,A,F12.6,4X,A,3F10.6,A)
1002 FORMAT(7X,A,F12.6,A)
  END SUBROUTINE print_d_parameters
  !
END SUBROUTINE zfs_anisotropy
