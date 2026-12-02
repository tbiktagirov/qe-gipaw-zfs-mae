!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
! Written by T. Biktagirov
!

!-----------------------------------------------------------------------
SUBROUTINE zfs( mae_ss )
  !-----------------------------------------------------------------------
  !
  ! Spin-spin (dipolar) ZFS / shape-MAE driver.
  ! Called from zfs_anisotropy (job = 'zfs' | 'mae').
  ! mae_ss: symmetrized spin-spin MAE tensor (cm^-1), as printed below.
  !
  USE kinds,                  ONLY : dp
  USE io_global,              ONLY : stdout
  USE constants,              ONLY : fpi, angstrom_au, rytoev, bohr_radius_si
  USE fft_base,               ONLY : dffts
  USE symme,                  ONLY : symmatrix
  USE klist,                  ONLY : nks
  USE mp,                     ONLY : mp_sum
  USE gipaw_module,           ONLY : nbnd_occ, iverbosity, job, ss_cache_mode
  USE lsda_mod,               ONLY : nspin, isk
  USE klist,                  ONLY : xk
  USE mp_pools,               ONLY : npool
  USE mp_bands,               ONLY : nbgrp
  USE mp_images,              ONLY : nimage
  USE uspp_param,             ONLY : upf
  USE ions_base,              ONLY : nsp

  !-- constants ----------------------------------------------------------
  IMPLICIT NONE
  real(dp), parameter :: mu0_by_fpi = 1e-7
  real(dp), parameter :: mu_Bohr = 9.27401e-24_dp
  real(dp), parameter :: bohr_radius = bohr_radius_si
  real(dp), parameter :: g_factor = 2.002319_dp
  real(dp), parameter :: J_to_cm = 5.03445e+22_dp
  !-- local variables ----------------------------------------------------
  real(dp) :: zfs_bare(3,3), zfs_bare_i(3,3)
  real(dp) :: zfs_gipaw_ae(3,3), zfs_gipaw_ps(3,3)
  real(dp) :: zfs_ss_tot(3,3)
  real(dp), intent(out) :: mae_ss(3,3)
  real(dp) :: v(3), axis(3,3), Dval, Eval
  real(dp) :: trace_bare, asym_bare, imag_bare
  real(dp) :: trace_ae, asym_ae, trace_ps, asym_ps
  integer :: alpha, beta, gamma, ityp, ik, nkhalf
  real(dp) :: spin, factor
  logical :: ifound
  logical :: ultrasoft_present

  if (nspin /= 2) call errore('zfs', 'spin-spin ZFS requires nspin = 2', 1)
  if (npool /= 1) call errore('zfs', 'spin-spin ZFS requires one k-point pool (-nk 1)', 1)
  if (nbgrp /= 1) call errore('zfs', 'spin-spin ZFS does not support band groups', 1)
  if (nimage /= 1) call errore('zfs', 'spin-spin ZFS does not support images', 1)
  if (dffts%has_task_groups) &
    call errore('zfs', 'spin-spin ZFS does not support FFT task groups', 1)
  if (nks < 2 .or. mod(nks,2) /= 0) &
    call errore('zfs', 'spin-spin ZFS requires paired spin k-points', 1)
  nkhalf = nks / 2
  do ik = 1, nkhalf
    if (isk(ik) /= 1 .or. isk(ik+nkhalf) /= 2) &
      call errore('zfs', 'spin k-point blocks must be ordered up/down', 1)
    if (maxval(abs(xk(:,ik)-xk(:,ik+nkhalf))) > 1.0e-10_dp) &
      call errore('zfs', 'spin k-point blocks must contain matching k-points', 1)
  enddo


  call start_clock('zfs')

  ! common factor (code units -> cm^-1 MAE: factor/4); spin from occupations
  spin =  0.5 * ( maxval(nbnd_occ(1:nks)) - minval(nbnd_occ(1:nks)) )
  factor =  mu0_by_fpi * g_factor**2 * mu_bohr**2 / bohr_radius ** 3 * J_to_cm

  ! plane-wave (bare) contribution
  call zfs_ss_bare(zfs_bare, zfs_bare_i)
  write(stdout,'(7X,"Plane-wave contribution ... done")')

  ! PAW reconstruction
  call zfs_correction("AE", zfs_gipaw_ae)
  call zfs_correction("PS", zfs_gipaw_ps)
  write(stdout,'(7X,"PAW reconstruction      ... done")')

  ! raw contributions and numerical diagnostics (before crystal-symmetry
  ! symmetrization; they do not modify the tensors)
  if (iverbosity > 20) then
    write(stdout,'(/,5X,"Raw plane-wave contribution (before symmetrization), cm^-1:")')
      do beta = 1, 3
        write(stdout,1000) (factor * zfs_bare(alpha,beta) / 4, alpha=1,3)
      enddo
    write(stdout,'(/,5X,"Raw PAW all-electron contribution (before symmetrization), cm^-1:")')
      do beta = 1, 3
        write(stdout,1000) (factor * zfs_gipaw_ae(alpha,beta) /4, alpha=1,3)
      enddo
    write(stdout,'(/,5X,"Raw PAW pseudo contribution (before symmetrization), cm^-1:")')
      do beta = 1, 3
        write(stdout,1000) (factor * zfs_gipaw_ps(alpha,beta) /4, alpha=1,3)
      enddo

    trace_bare = zfs_bare(1,1) + zfs_bare(2,2) + zfs_bare(3,3)
    asym_bare = maxval(abs(zfs_bare - transpose(zfs_bare)))
    imag_bare = maxval(abs(zfs_bare_i))
    trace_ae   = zfs_gipaw_ae(1,1) + zfs_gipaw_ae(2,2) + zfs_gipaw_ae(3,3)
    asym_ae    = maxval(abs(zfs_gipaw_ae - transpose(zfs_gipaw_ae)))
    trace_ps   = zfs_gipaw_ps(1,1) + zfs_gipaw_ps(2,2) + zfs_gipaw_ps(3,3)
    asym_ps    = maxval(abs(zfs_gipaw_ps - transpose(zfs_gipaw_ps)))

    write(stdout,'(/,5X,"Numerical diagnostics, raw spin-spin MAE contributions (before symmetrization), cm^-1:")')
    write(stdout,'(7X,"Plane-wave contribution : trace =",ES13.5,"  max. antisymmetric part =",ES13.5)') &
                 factor*trace_bare/4, factor*asym_bare/4
    write(stdout,'(7X,"                          max. imaginary part =",ES13.5)') factor*imag_bare/4
    write(stdout,'(7X,"PAW all-electron        : trace =",ES13.5,"  max. antisymmetric part =",ES13.5)') &
                 factor*trace_ae/4, factor*asym_ae/4
    write(stdout,'(7X,"PAW pseudo              : trace =",ES13.5,"  max. antisymmetric part =",ES13.5)') &
                 factor*trace_ps/4, factor*asym_ps/4
  endif

  !sum of all contributions
  zfs_ss_tot(:,:) = zfs_bare(:,:) + zfs_gipaw_ae(:,:) - zfs_gipaw_ps(:,:)

  call symmatrix(zfs_ss_tot)
  call symmatrix(zfs_bare)
  call symmatrix(zfs_gipaw_ae)
  call symmatrix(zfs_gipaw_ps)

  ! decomposition of the (symmetrized) spin-spin MAE; the total is reported
  ! in the final summary
  if (iverbosity > 10) then
    write(stdout,'(/,5X,"Symmetrized spin-spin MAE, cm^-1:")')
    write(stdout,'(5X,"----- Plane-wave contribution -----")')
      do beta = 1, 3
        write(stdout,1000) (factor * zfs_bare(alpha,beta) /4, alpha=1,3)
      enddo
    write(stdout,'(5X,"----- PAW reconstruction (all-electron - pseudo) -----")')
       do beta = 1, 3
         write(stdout,1000) (factor * (zfs_gipaw_ae(alpha,beta) &
                           - zfs_gipaw_ps(alpha,beta)) /4, alpha=1,3)
       enddo
  endif

1000 FORMAT(5X,3(ES14.7,2X))

  ultrasoft_present = .false.
  do ityp = 1, nsp
    ! QE 7.5: tvanp = .true. for ultrasoft and PAW datasets (not norm-conserving)
    if (upf(ityp)%tvanp) ultrasoft_present = .true.
  enddo
  if (ultrasoft_present) then
    write(stdout,'(/,5X,A)') &
      'WARNING: Spin-spin ZFS/MAE is formulated and validated for norm-conserving pseudopotentials.'
    write(stdout,'(5X,A)') &
      '         Ultrasoft/PAW-dataset results are not validated.'
  endif

  ! symmetrized spin-spin MAE tensor (cm^-1), returned to zfs_anisotropy
  mae_ss(:,:) = factor * zfs_ss_tot(:,:) / 4

  call stop_clock('zfs')

END SUBROUTINE zfs



!-----------------------------------------------------------------------
SUBROUTINE zfs_ss_bare(zfs_bare, zfs_bare_i)
  !-----------------------------------------------------------------------
  !
  ! ... Get the charge density on the smooth grid
  !
  USE kinds,                  ONLY : dp
  USE mp_wave
  USE io_global,              ONLY : stdout,ionode_id
  USE mp_world,               ONLY : mpime,nproc
  USE mp,                     ONLY : mp_sum, mp_max
  USE mp_global,              ONLY : inter_pool_comm, intra_pool_comm
  USE kinds,                  ONLY : i8b
  USE lsda_mod,               ONLY : current_spin, isk, nspin
  USE wvfct,                  ONLY : nbnd, npwx, npw, wg, g2kin, &
                                     current_k
  USE constants,              ONLY : tpi, fpi
  USE gvecw,                  ONLY : gcutw
  USE klist,                  ONLY : nks, xk, igk_k, ngk
  USE gvect,                  ONLY : ngm, ngm_g, g, gg, gstart, ig_l2g
  USE gvecs,                  ONLY : ngms
  USE wavefunctions,  ONLY : evc
  USE cell_base,              ONLY : tpiba2, omega
  USE io_files,               ONLY : nwordwfc, iunwfc
  USE buffers,                ONLY : get_buffer
  USE fft_base,               ONLY : dffts, dfftp
  USE fft_interfaces,         ONLY : invfft, fwfft
  USE gipaw_module,           ONLY : job, nbnd_occ, iverbosity, ss_cache_mode
  !-- parameters ---------------------------------------------------------
  IMPLICIT NONE
  real(dp), intent(out) :: zfs_bare(3,3), zfs_bare_i(3,3)
  !-- local variables ----------------------------------------------------
  character(len=32) :: cache_mode
  character(len=4), parameter :: spinlab(2) = (/ 'up  ', 'down' /)
  logical :: low_memory
  complex(dp) :: psic_i(dffts%nnr), psic_j(dffts%nnr)
  complex(dp), allocatable :: psic_cache(:,:,:)
  complex(dp), allocatable :: rho_diag_g_cache(:,:,:), rho_diag_minus_g_cache(:,:,:)
  complex(dp) :: rho1(dffts%nnr), rho2(dffts%nnr),rho3(dffts%nnr)
  complex(dp), allocatable :: zfs_g(:,:,:)
  integer :: ibnd, jbnd, nk, ik, jk, alpha, beta, ig, jg, ir
  integer, allocatable :: g_order(:), g_scratch(:)
  integer :: width, left, mid, right, ia, ib, ic, candidate, lo, hi, imid
  real(dp) :: target_g(3)
  integer :: ik_cache, ik_slot, nocc_cache(2), npw_cache(2), max_occ
  integer :: current_spin_i, current_spin_j, s_weight
  real(dp) :: fac
  integer :: gknum, igm_l2g(ngm)
  real(dp) :: tmp_g(3,ngm_g)
  real(dp) :: trace
  logical ::  ifound
  integer :: nmiss_g
  integer(i8b) :: mem_orb, mem_dens
  real(dp) :: mem(4)   ! bytes; exact in double precision up to 2^53
  real(dp), parameter :: gib = 1073741824.0_dp
  complex(dp):: tmp
  complex(dp) :: rho1_g(ngms),rho2_g(ngms),rho3_g(ngms)   ! size ngms (not npw)
  complex(dp) :: rho2_g_tot(ngm_g)
  complex(dp) :: rho_diag_g_work(ngms)


  zfs_bare(:,:) = (0.d0,0.d0)
  zfs_bare_i(:,:) = (0.d0,0.d0)

  cache_mode = trim(adjustl(ss_cache_mode))
  low_memory = cache_mode == 'low_memory'
  if (.not.low_memory .and. cache_mode /= 'full') then
     call errore('zfs_ss_bare', 'ss_cache_mode must be full or low_memory', 1)
  endif
  allocate( zfs_g(ngms,3,3) )
  max_occ = maxval(nbnd_occ(1:nks))
  !
  ! ... memory estimate of the cache arrays below (diagnostic output only;
  ! ... printed and flushed before allocation, to stay visible on OOM)
  mem_orb  = 16_i8b * int(dffts%nnr,i8b) * int(max_occ,i8b) * 2_i8b
  mem_dens = 0_i8b
  if (.not.low_memory) mem_dens = 2_i8b * 16_i8b * int(ngms,i8b) * int(max_occ,i8b) * 2_i8b
  mem(1:3) = (/ dble(mem_orb), dble(mem_dens), dble(mem_orb + mem_dens) /)
  call mp_max( mem(1:3), intra_pool_comm )            ! maxima per rank
  mem(4) = dble(mem_orb + mem_dens)
  call mp_sum( mem(4), intra_pool_comm )              ! sum over ranks
  write(stdout,'(7X,"Cache memory estimate:")')
  write(stdout,'(9X,"Cache mode                    : ",A)') trim(cache_mode)
  write(stdout,'(9X,"Occupied-orbital cache        : ",F10.2," GiB/rank")') mem(1)/gib
  write(stdout,'(9X,"Diagonal-density caches       : ",F10.2," GiB/rank")') mem(2)/gib
  write(stdout,'(9X,"Total cache (maximum per rank): ",F10.2," GiB")') mem(3)/gib
  write(stdout,'(9X,"Total cache (all MPI ranks)   : ",F10.2," GiB")') mem(4)/gib
  write(stdout,'(9X,"(cache arrays only; excludes other QE/GIPAW allocations,")')
  write(stdout,'(9X," FFT workspaces and temporary arrays)")')
  flush(stdout)
  !
  allocate( psic_cache(dffts%nnr,max_occ,2) )
  if (.not.low_memory) then
     allocate( rho_diag_g_cache(ngms,max_occ,2) )
     allocate( rho_diag_minus_g_cache(ngms,max_occ,2) )
  endif
  zfs_g(:,:,:) = (0.d0,0.d0)

  ! list of -G indices
  tmp_g(:,:) = (0.d0,0.d0)
  igm_l2g(:) = 0.d0
  do ig = 1, ngm
      tmp_g(:,ig_l2g(ig)) = g(:,ig)
  enddo
  call mp_sum( tmp_g , intra_pool_comm )

  ! sort the global G vectors lexicographically and find -G by binary
  ! search (exact equality of Cartesian coordinates)
  nmiss_g = 0
  allocate(g_order(ngm_g), g_scratch(ngm_g))
  do jg = 1, ngm_g
     g_order(jg) = jg
  enddo

  ! Bottom-up mergesort of global indices, O(ngm_g log ngm_g).
  width = 1
  do while (width < ngm_g)
     left = 1
     do while (left <= ngm_g)
        mid = left + min(width, ngm_g-left+1) - 1
        right = mid + min(width, ngm_g-mid)
        ia = left
        ib = mid + 1
        ic = left
        do while (ia <= mid .and. ib <= right)
           ! Compare x, then y, then z, with the original exact values.
           if (g_lex_le(tmp_g(:,g_order(ia)), tmp_g(:,g_order(ib)))) then
              g_scratch(ic) = g_order(ia)
              ia = ia + 1
           else
              g_scratch(ic) = g_order(ib)
              ib = ib + 1
           endif
           ic = ic + 1
        enddo
        do while (ia <= mid)
           g_scratch(ic) = g_order(ia)
           ia = ia + 1
           ic = ic + 1
        enddo
        do while (ib <= right)
           g_scratch(ic) = g_order(ib)
           ib = ib + 1
           ic = ic + 1
        enddo
        left = right + 1
     enddo
     g_order(:) = g_scratch(:)
     if (width > ngm_g/2) exit  ! avoid integer overflow on doubling
     width = 2 * width
  enddo

  do ig = 1, ngm
     target_g(:) = -g(:,ig)
     lo = 1
     hi = ngm_g
     ifound = .false.
     do while (lo <= hi)
        imid = lo + (hi-lo)/2
        candidate = g_order(imid)
        if (all(tmp_g(:,candidate) == target_g(:))) then
           igm_l2g(ig) = candidate
           ifound = .true.
           exit
        else if (g_lex_lt(tmp_g(:,candidate), target_g)) then
           lo = imid + 1
        else
           hi = imid - 1
        endif
     enddo
     if (.not.ifound) nmiss_g = nmiss_g + 1
  enddo
  ! report once (count over all ranks of the pool); output only, the
  ! index table igm_l2g is left exactly as before
  call mp_sum( nmiss_g, intra_pool_comm )
  if (nmiss_g > 0) then
     write(stdout,'(5X,"WARNING: spin-spin plane-wave term: no -G partner found for ",I0, &
          &" of ",I0," G-vectors.")') nmiss_g, ngm_g
     write(stdout,'(5X,"         The G-vector set is not inversion-symmetric; the spin-spin")')
     write(stdout,'(5X,"         result is not reliable.")')
  endif
  deallocate(g_order, g_scratch)


do nk = 1, nks/2

  ! cache the occupied real-space wavefunctions for the two spin
  ! k-points associated with this spatial k-point
  psic_cache(:,:,:) = (0.d0,0.d0)
  if (.not.low_memory) then
     rho_diag_g_cache(:,:,:) = (0.d0,0.d0)
     rho_diag_minus_g_cache(:,:,:) = (0.d0,0.d0)
  endif
  do ik_slot = 1, 2
     if (ik_slot == 1) then
        ik_cache = nk
     else
        ik_cache = nk + nks/2
     endif
     nocc_cache(ik_slot) = nbnd_occ(ik_cache)

     call gk_sort(xk(1,ik_cache), ngm, g, gcutw, npw, &
                  igk_k(1,ik_cache), g2kin)
     npw_cache(ik_slot) = npw
     call get_buffer(evc, nwordwfc, iunwfc, ik_cache)

     do ibnd = 1, nocc_cache(ik_slot)
        psic_i(:) = (0.d0,0.d0)
        psic_i(dffts%nl(igk_k(1:npw,ik_cache))) = evc(1:npw,ibnd)
        call invfft('Wave', psic_i, dffts)
        psic_cache(:,ibnd,ik_slot) = psic_i(:)

        if (.not.low_memory) then
        ! cache each diagonal density once per occupied orbital: truncate
        ! to the current npw prefix, then apply the mergewf/splitwf G -> -G mapping
        rho1(:) = conjg(psic_i(:)) * psic_i(:) / omega
        call fwfft('Rho', rho1, dffts)
        rho_diag_g_work(:) = (0.d0,0.d0)
        rho_diag_g_work(1:npw) = rho1(dffts%nl(1:npw))
        rho_diag_g_cache(1:npw,ibnd,ik_slot) = rho_diag_g_work(1:npw)

        rho2_g_tot(:) = (0.d0,0.d0)
        call mergewf(rho_diag_g_work,rho2_g_tot,npw,ig_l2g, &
                     mpime,nproc,ionode_id,intra_pool_comm)
        call splitwf(rho_diag_g_work,rho2_g_tot,npw,igm_l2g, &
                     mpime,nproc,ionode_id,intra_pool_comm)
        rho_diag_minus_g_cache(1:npw,ibnd,ik_slot) = &
             rho_diag_g_work(1:npw)
        endif
     enddo
  enddo

  do ik = nk, nk+nks/2, nks/2
     current_spin_i = isk(ik)
     do jk = nk, nk+nks/2, nks/2
       current_spin_j = isk(jk)

       if (iverbosity > 20) then
       ! spin-resolved k-point indices (ik, jk run over both spin blocks)
       write(stdout,'(7X,"Spin-resolved k-point pair:",I5," (k-point",I5,", spin ",A,") and",I5, &
                    &" (k-point",I5,", spin ",A,")")') ik, nk, trim(spinlab(isk(ik))), jk, nk, trim(spinlab(isk(jk)))
       endif

       ! loop over bands
       do ibnd = 1, nbnd
         do jbnd = ibnd, nbnd

           if ((current_spin_i .eq. current_spin_j) .and. (ibnd .eq. jbnd)) CYCLE
           if ((ibnd > nbnd_occ(ik)) .or. (jbnd > nbnd_occ(jk))) CYCLE


           zfs_g(:,:,:) = (0.d0,0.d0)

           psic_i(:) = (0.d0,0.d0)
           psic_j(:) = (0.d0,0.d0)

           ! rho1/rho2 (low mode) and rho3 are fully assigned before FFT.


           rho1_g(:) = (0.d0,0.d0)
           rho2_g(:) = (0.d0,0.d0)
           rho3_g(:) = (0.d0,0.d0)


           if (ik == nk) then
              psic_i(:) = psic_cache(:,ibnd,1)
           else
              psic_i(:) = psic_cache(:,ibnd,2)
           endif

           if (jk == nk) then
              psic_j(:) = psic_cache(:,jbnd,1)
           else
              psic_j(:) = psic_cache(:,jbnd,2)
           endif

           ! npw of this spin k-point, as in the orbital cache
           if (jk == nk) then
              npw = npw_cache(1)
           else
              npw = npw_cache(2)
           endif


           if (low_memory) then
              ! recompute both diagonal densities (same npw truncation and
              ! mergewf/splitwf mapping as in the cache)
              rho1(:) = conjg(psic_i(:)) * psic_i(:) / omega
              call fwfft('Rho',rho1,dffts)
              rho1_g(1:npw) = rho1(dffts%nl(1:npw))

              rho2(:) = conjg(psic_j(:)) * psic_j(:) / omega
              call fwfft('Rho',rho2,dffts)
              rho2_g(1:npw) = rho2(dffts%nl(1:npw))
              rho2_g_tot(:) = (0.d0,0.d0)
              call mergewf(rho2_g,rho2_g_tot,npw,ig_l2g, &
                           mpime,nproc,ionode_id,intra_pool_comm)
              call splitwf(rho2_g,rho2_g_tot,npw,igm_l2g, &
                           mpime,nproc,ionode_id,intra_pool_comm)
           else
           ! rho2(-G) from the cached mergewf/splitwf mapping, not from
           ! Hermitian conjugation
           if (ik == nk) then
              rho1_g(1:npw) = rho_diag_g_cache(1:npw,ibnd,1)
           else
              rho1_g(1:npw) = rho_diag_g_cache(1:npw,ibnd,2)
           endif

           if (jk == nk) then
              rho2_g(1:npw) = rho_diag_minus_g_cache(1:npw,jbnd,1)
           else
              rho2_g(1:npw) = rho_diag_minus_g_cache(1:npw,jbnd,2)
           endif

           endif

           ! Only the transition density remains pair-dependent.
           rho3(:) = conjg(psic_i(:)) * psic_j(:) / omega
           call fwfft('Rho', rho3, dffts)
           rho3_g(1:npw) = rho3(dffts%nl(1:npw))
           !different signs for Coulomb-like and exchange-like terms
           s_weight = -1
           if ( current_spin_j .eq. current_spin_i) s_weight = +1

           !common factor; also takes into account double counting
           fac = fpi * omega
           if (ibnd .eq. jbnd) fac = tpi * omega

           do ig = gstart, npw
             trace = 1.d0/3.d0 * gg(ig)
             do alpha = 1, 3
                zfs_g(ig,alpha,alpha) = - trace
                do beta = 1, 3
                      zfs_g(ig,alpha,beta) = (zfs_g(ig,alpha,beta) &
                                + g(alpha,ig)*g(beta,ig))/gg(ig) &
                                * sqrt(wg(ibnd,ik)*wg(jbnd,jk)) &
                               *( rho1_g(ig) * rho2_g(ig) &
                                - conjg(rho3_g(ig))*rho3_g(ig)  )
                enddo
             enddo
           enddo

            do ig = gstart, ngms
               zfs_bare_i(:,:) = zfs_bare_i(:,:) + s_weight * fac * aimag(zfs_g(ig,:,:))
               zfs_bare(:,:) = zfs_bare(:,:) + s_weight * fac * real(zfs_g(ig,:,:), kind=dp)
           enddo

         enddo
       enddo

     enddo
  enddo

enddo
deallocate( zfs_g )
deallocate( psic_cache )
if (allocated(rho_diag_g_cache)) deallocate(rho_diag_g_cache)
if (allocated(rho_diag_minus_g_cache)) deallocate(rho_diag_minus_g_cache)

1005 FORMAT(5X,A,I6,A,I6)

#ifdef __MPI
  call mp_sum( zfs_bare,   intra_pool_comm )
  call mp_sum( zfs_bare_i, intra_pool_comm )
#endif



CONTAINS

  pure logical function g_lex_lt(a,b)
    real(dp), intent(in) :: a(3), b(3)
    integer :: d
    g_lex_lt = .false.
    do d = 1, 3
       if (a(d) < b(d)) then
          g_lex_lt = .true.
          return
       else if (a(d) > b(d)) then
          return
       endif
    enddo
  end function g_lex_lt

  pure logical function g_lex_le(a,b)
    real(dp), intent(in) :: a(3), b(3)
    g_lex_le = .not. g_lex_lt(b,a)
  end function g_lex_le

END SUBROUTINE zfs_ss_bare




!-----------------------------------------------------------------------
SUBROUTINE zfs_correction(contr, zfs_corr_tens)
  !-----------------------------------------------------------------------
  !
  !The method developed in: T. Biktagirov, W.G. Schmidt, U. Gerstmann, PRB 97, 115135 (2018)
  !Ref[1] G. Kresse and D. Joubert, Phys. Rev. B (1999)
  !Ref[2] J. Paier, R. Hirschl, M. Marsman, and G. Kresse, J. Chem. Phys (2005)
  !

  USE io_files,              ONLY : nwordwfc, iunwfc
  USE kinds,                 ONLY : dp
  USE uspp,                  ONLY : ap
  USE atom,                  ONLY : rgrid
  USE gvect,                 ONLY : g, ngm
  USE klist,                 ONLY : nks, xk, wk, igk_k
  USE cell_base,             ONLY : tpiba2
  USE ions_base,             ONLY : nat, ityp, ntyp => nsp
  USE wvfct,                 ONLY : npwx, nbnd, npw, g2kin, &
                                    current_k, wg
  USE lsda_mod,              ONLY : current_spin, nspin, isk
  USE wavefunctions,  ONLY : evc
  USE becmod,                ONLY : calbec
  USE constants,             ONLY : pi, fpi
  USE buffers
  USE gvecw,                 ONLY : gcutw
  USE scf,                   ONLY : rho
  USE paw_gipaw,             ONLY : paw_recon, paw_nkb, paw_vkb, paw_becp
  USE gipaw_module,          ONLY : job, nbnd_occ
  USE mp_global,             ONLY : intra_pool_comm, inter_pool_comm
  USE mp,                    ONLY : mp_sum
  !-- parameters ---------------------------------------------------------
  IMPLICIT NONE
  real(dp), intent(out) :: zfs_corr_tens(3,3)
  character(len=2),intent(in) :: contr ! "AE"= all-electron or "PS"=pseudo
  !-- local variables ----------------------------------------------------
  integer :: j, nt, ibnd, jbnd, il1, il2, il3, il4, nk, ik, jk, nbs1, nbs2, nbs3, nbs4
  integer :: lm, m1, m2, m3, m4, lm1, lm2, lm3, lm4, l1, l2, l3, l4
  integer :: nrc, kkpsi, nbeta
  integer :: ijkb0, ih, jh, ph, qh, na, ikb, jkb, pkb, qkb, r_first
  integer :: current_spin_i, current_spin_j
  integer :: s_weight, delta_ij, delta_pq
  real(dp) :: al(2), ql(2), al_0(2), ql_0(2)
  complex(dp) :: bec_product
  real(dp) :: fac, pair_weight
  real(dp) :: tmp1, tmp2
  real(dp), allocatable ::  wee1(:,:,:,:,:),wee2(:,:,:,:,:)
  complex(dp), allocatable :: zfs_corr(:), paw_becp_ik(:,:), paw_becp_jk(:,:)

  allocate( zfs_corr(9) )
  zfs_corr = 0.0_dp

  fac = 0.5_dp  ! accounts for double counting

! calculating densities
  nbeta = maxval(paw_recon(1:ntyp)%paw_nbeta)
  allocate( wee1(ntyp,nbeta,nbeta,nbeta,nbeta) )
  allocate( wee2(ntyp,nbeta,nbeta,nbeta,nbeta) )

  wee1 = 0.0_dp
  wee2 = 0.0_dp

  do nt = 1, ntyp
     do il1 = 1, paw_recon(nt)%paw_nbeta
       do il2 = 1, paw_recon(nt)%paw_nbeta
         do il3 = 1, paw_recon(nt)%paw_nbeta
           do il4 = 1, paw_recon(nt)%paw_nbeta
           call ZFS_wee(nt, il1, il2, il3, il4, contr, 1, tmp1)
           wee1(nt, il1, il2, il3, il4) = tmp1
           call ZFS_wee(nt, il1, il2, il3, il4, contr, 2, tmp2)
           wee2(nt, il1, il2, il3, il4) = tmp2
           enddo
         enddo
       enddo
     enddo
  enddo

 !  calculate the reconstruction part
 ! loop over k-points
 do nk = 1, nks/2
  do ik = nk, nk+nks/2, nks/2
   current_spin_i = isk(ik)
   call gk_sort ( xk(1,ik), ngm, g, gcutw, npw, igk_k(:,ik), g2kin )
   call get_buffer ( evc, nwordwfc, iunwfc, ik)
   call init_gipaw_2 ( npw, igk_k(1,ik), xk(1,ik), paw_vkb )
   call calbec ( npw, paw_vkb, evc, paw_becp )
   allocate(paw_becp_ik(size(paw_becp,1),size(paw_becp,2)))
   paw_becp_ik = paw_becp

   do jk = nk, nk+nks/2, nks/2
     current_spin_j = isk(jk)

     if ( current_spin_j .eq.  current_spin_i) then
        s_weight = +1
     else
        s_weight = -1
     endif

     call gk_sort ( xk(1,jk), ngm, g, gcutw, npw, igk_k(:,jk), g2kin )
     call get_buffer ( evc, nwordwfc, iunwfc, jk)
     call init_gipaw_2 ( npw, igk_k(1,jk), xk(1,jk), paw_vkb )
     call calbec ( npw, paw_vkb, evc, paw_becp )
     allocate(paw_becp_jk(size(paw_becp,1),size(paw_becp,2)))
     paw_becp_jk = paw_becp

     do ibnd = 1,nbnd
      do jbnd = 1,nbnd

        if ((current_spin_i .eq. current_spin_j) .and. (ibnd .eq. jbnd)) CYCLE
        if ((ibnd > nbnd_occ(ik)) .or. (jbnd > nbnd_occ(jk))) CYCLE

        ! Orbital-pair invariant: evaluate once rather than per projector triple.
        pair_weight = fac * s_weight * sqrt(wg(ibnd,ik)*wg(jbnd,jk))
        ijkb0 = 0
        do nt = 1, ntyp
           do na = 1, nat
            if ( ityp(na) == nt ) then

               do ih = 1, paw_recon(nt)%paw_nh
                ikb = ijkb0 + ih
                nbs1 = paw_recon(nt)%paw_indv(ih)
                l1 = paw_recon(nt)%paw_nhtol(ih)
                m1 = paw_recon(nt)%paw_nhtom(ih)
                lm1 = m1 + l1**2
                  do ph = 1, paw_recon(nt)%paw_nh
                   pkb = ijkb0 + ph
                   nbs3 = paw_recon(nt)%paw_indv(ph)
                   l3 = paw_recon(nt)%paw_nhtol(ph)
                   m3 = paw_recon(nt)%paw_nhtom(ph)
                   lm3 = m3 + l3**2
                   do qh = 1, paw_recon(nt)%paw_nh
                    qkb = ijkb0 + qh
                    nbs4 = paw_recon(nt)%paw_indv(qh)
                    l4 = paw_recon(nt)%paw_nhtol(qh)
                    m4 = paw_recon(nt)%paw_nhtom(qh)
                    lm4 = m4 + l4**2

                    delta_pq = 0
                    if (ph .eq. qh) delta_pq = 1

                    bec_product= paw_becp_ik(ikb,ibnd) * conjg( paw_becp_ik(ikb,ibnd) ) &
                               * paw_becp_jk(pkb,jbnd) * conjg( paw_becp_jk(qkb,jbnd) ) &
                               -(paw_becp_jk(ikb,jbnd) * conjg( paw_becp_ik(ikb,ibnd) ) &
                               * paw_becp_ik(pkb,ibnd) * conjg( paw_becp_jk(qkb,jbnd) ) )

                    do lm = 5, 9
                      zfs_corr(lm) = zfs_corr(lm) &
                                   + pair_weight * bec_product &
                                   * ( ap(lm,lm1,lm1) * delta_pq &
                                   * wee1(nt,nbs1,nbs1,nbs3,nbs4)  &  !density for r'> r
                                   +   ap(lm,lm3,lm4)  &
                                   * wee2(nt,nbs1,nbs1,nbs3,nbs4) ) !density for r'< r

                    enddo

                   enddo
                  enddo
               enddo

               ijkb0 = ijkb0 + paw_recon(nt)%paw_nh
            endif

           enddo
        enddo

      enddo
     enddo

     deallocate(paw_becp_jk)
   enddo

   deallocate(paw_becp_ik)
  enddo
enddo


  !  transform in cartesian coordinates
  zfs_corr_tens(1,1) =  sqrt(3.0_dp) * zfs_corr(8) - zfs_corr(5)
  zfs_corr_tens(2,2) = -sqrt(3.0_dp) * zfs_corr(8) - zfs_corr(5)
  zfs_corr_tens(3,3) = 2.0_dp * zfs_corr(5)
  zfs_corr_tens(1,2) = sqrt(3.0_dp) * zfs_corr(9)
  zfs_corr_tens(2,1) = zfs_corr_tens(1,2)
  zfs_corr_tens(1,3) = -zfs_corr(6) * sqrt(3.0_dp)
  zfs_corr_tens(3,1) = zfs_corr_tens(1,3)
  zfs_corr_tens(2,3) = -zfs_corr(7) * sqrt(3.0_dp)
  zfs_corr_tens(3,2) = zfs_corr_tens(2,3)

  zfs_corr_tens = -sqrt(4.0_dp*pi/5.0_dp)*zfs_corr_tens

  deallocate ( zfs_corr )
  deallocate ( wee1 )
  deallocate ( wee2 )

END SUBROUTINE zfs_correction


!----------------------------------------------------------------------------
SUBROUTINE ZFS_wee(nt, l1, l2, l3, l4, contr,flag,wee)
!----------------------------------------------------------------------------

      !Calculating the two-electron four-partial-wave integral
      !
  USE kinds,                 ONLY : dp
  USE paw_gipaw,             ONLY : paw_recon
  USE atom,                  ONLY : rgrid
  USE constants,             ONLY : fpi
  USE io_global,             ONLY : stdout
      !
      !
  IMPLICIT NONE
      !
  integer, intent(in) :: nt
  integer, intent(in) :: l1, l2, l3, l4
  character(len=2),intent(in) :: contr ! "AE"= all-electron or "PS"=pseudo
  integer, intent(in) :: flag
  real(dp), intent(out) :: wee
      !
  integer :: r_first, nrc, i, j
  real(dp) :: w1, w2
  real(dp), allocatable :: aux1(:), aux2(:)
  real(dp) :: al(2), ql(2), al_0(2), ql_0(2)
      !
      !
   r_first = 1
   if ( abs ( rgrid(nt)%r(1) ) < 1d-8 ) r_first = 2
   nrc = paw_recon(nt)%psphi(l1)%label%nrc
   allocate(aux1(nrc))
   allocate(aux2(nrc))
   aux1 = 0.0_dp


   if (flag .eq. 1) then
      do i = r_first, nrc !loop for r
          aux2 = 0.0_dp
          do j = r_first, i !loop for r'
               if (contr == 'AE') then
               aux2(j) = paw_recon(nt)%aephi(l3)%psi(j) &
                       * paw_recon(nt)%aephi(l4)%psi(j)
               else
               aux2(j) = paw_recon(nt)%psphi(l3)%psi(j) &
                       * paw_recon(nt)%psphi(l4)%psi(j)
               endif
          enddo
          call simpson(nrc,aux2,rgrid(nt)%rab,w1)
          if (contr == 'AE') then
          aux1(i) = paw_recon(nt)%aephi(l1)%psi(i) &
                  * paw_recon(nt)%aephi(l2)%psi(i) * w1  / rgrid(nt)%r(i)**3
          else
          aux1(i) = paw_recon(nt)%psphi(l1)%psi(i) &
                  * paw_recon(nt)%psphi(l2)%psi(i) * w1  / rgrid(nt)%r(i)**3
          endif
      enddo
   else
      do i = r_first, nrc   !loop for r'
          aux2 = 0.0_dp
          do j = r_first, i   !loop for r
               if (contr == 'AE') then
               aux2(j) = paw_recon(nt)%aephi(l1)%psi(j) &
                       * paw_recon(nt)%aephi(l2)%psi(j)
               else
               aux2(j) = paw_recon(nt)%psphi(l1)%psi(j) &
                       * paw_recon(nt)%psphi(l2)%psi(j)
               endif
          enddo
          call simpson(nrc,aux2,rgrid(nt)%rab,w2)
          if (contr == 'AE') then
          aux1(i) = paw_recon(nt)%aephi(l3)%psi(i) &
                  * paw_recon(nt)%aephi(l4)%psi(i) / rgrid(nt)%r(i)**3 * w2
          else
          aux1(i) = paw_recon(nt)%psphi(l3)%psi(i) &
                  * paw_recon(nt)%psphi(l4)%psi(i) / rgrid(nt)%r(i)**3 * w2
          endif
      enddo
   endif
   call simpson(nrc,aux1,rgrid(nt)%rab,wee)
   deallocate(aux1)
   deallocate(aux2)

END SUBROUTINE ZFS_wee
