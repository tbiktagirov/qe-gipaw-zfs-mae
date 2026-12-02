!
! Copyright (C) 2001-2026 Quantum ESPRESSO group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!-----------------------------------------------------------------------
MODULE zfs_output_module
  !-----------------------------------------------------------------------
  !
  ! ... Presentation helpers for the MAE/ZFS output (job = 'zfs' | 'mae').
  ! ... They do not modify tensors or eigenvalues; only the printed sign of
  ! ... eigenvectors and the labelling of degenerate principal values.
  ! ...
  ! ... Eigenvector sign: the Cartesian component of largest magnitude is made
  ! ... positive; on a tie (within 1e-8) the first such component (x, y, z).
  ! ...
  ! ... Degeneracy: principal values a, b are degenerate if
  ! ...    |a - b| <= max( zfs_degen_rtol * max_i |v_i| , zfs_degen_atol ).
  ! ... zfs_degen_rtol = 1e-6 (relative to the largest principal value),
  ! ... zfs_degen_atol = 1e-10 cm^-1 (floor for vanishing tensors).
  !
  USE kinds,     ONLY : dp
  USE io_global, ONLY : stdout
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: zfs_print_tensor, zfs_principal, zfs_print_principal, &
            zfs_print_mae_classification, zfs_print_mae_oneline
  REAL(dp), PARAMETER, PUBLIC :: zfs_degen_rtol = 1.d-6, zfs_degen_atol = 1.d-10
  !
CONTAINS
  !
  !---------------------------------------------------------------------
  SUBROUTINE zfs_print_tensor( title, t )
    !---------------------------------------------------------------------
    ! same layout as the kernels: line j lists T(1..3, j)
    CHARACTER(len=*), INTENT(IN) :: title
    REAL(dp), INTENT(IN) :: t(3,3)
    INTEGER :: i, j
    WRITE(stdout,'(5X,A)') title
    DO j = 1, 3
       WRITE(stdout,'(5X,3(ES14.7,2X))') (t(i,j), i=1,3)
    ENDDO
    WRITE(stdout,*)
  END SUBROUTINE zfs_print_tensor
  !
  !---------------------------------------------------------------------
  SUBROUTINE axis_sign( vec )
    !---------------------------------------------------------------------
    REAL(dp), INTENT(INOUT) :: vec(3)
    REAL(dp) :: amax
    INTEGER :: i
    amax = MAXVAL(ABS(vec))
    DO i = 1, 3
       IF ( ABS(vec(i)) >= amax - 1.d-8 ) THEN
          IF ( vec(i) < 0.d0 ) vec = -vec
          RETURN
       ENDIF
    ENDDO
  END SUBROUTINE axis_sign
  !
  !---------------------------------------------------------------------
  SUBROUTINE zfs_principal( t, v, ax, ndeg, iuniq )
    !---------------------------------------------------------------------
    ! principal values/axes (principal_axis: order and values unchanged),
    ! sign convention applied to the axes, degeneracy analysis:
    !   ndeg = 0: three distinct values (iuniq = 0)
    !   ndeg = 2: one degenerate pair, iuniq = index of the unique value
    !   ndeg = 3: all three degenerate (isotropic within tolerance)
    REAL(dp), INTENT(IN)  :: t(3,3)
    REAL(dp), INTENT(OUT) :: v(3), ax(3,3)
    INTEGER,  INTENT(OUT) :: ndeg, iuniq
    LOGICAL :: d12, d13, d23
    REAL(dp) :: tol
    INTEGER :: i
    CALL principal_axis( t, v, ax )
    DO i = 1, 3
       CALL axis_sign( ax(:,i) )
    ENDDO
    tol = MAX( zfs_degen_rtol * MAXVAL(ABS(v)), zfs_degen_atol )
    d12 = ABS(v(1)-v(2)) <= tol
    d13 = ABS(v(1)-v(3)) <= tol
    d23 = ABS(v(2)-v(3)) <= tol
    ndeg = 0
    iuniq = 0
    IF ( (d12 .AND. d13) .OR. (d12 .AND. d23) .OR. (d13 .AND. d23) ) THEN
       ndeg = 3
    ELSEIF ( d12 ) THEN
       ndeg = 2; iuniq = 3
    ELSEIF ( d13 ) THEN
       ndeg = 2; iuniq = 2
    ELSEIF ( d23 ) THEN
       ndeg = 2; iuniq = 1
    ENDIF
  END SUBROUTINE zfs_principal
  !
  !---------------------------------------------------------------------
  SUBROUTINE zfs_print_principal( v, ax, ndeg, iuniq, lab, vfmt, no_plane )
    !---------------------------------------------------------------------
    ! lab(i): labels of the principal values (e.g. 'MAE_1', 'Dxx');
    ! vfmt: Fortran edit descriptor for the values (e.g. 'F12.6')
    REAL(dp), INTENT(IN) :: v(3), ax(3,3)
    INTEGER,  INTENT(IN) :: ndeg, iuniq
    CHARACTER(len=*), INTENT(IN) :: lab(3), vfmt
    ! no_plane: omit the 'Degenerate plane' line (an easy/hard classification
    ! that names the plane follows, e.g. for the summary MAE tensor)
    LOGICAL, INTENT(IN), OPTIONAL :: no_plane
    LOGICAL :: plane
    INTEGER :: i
    DO i = 1, 3
       IF ( ndeg == 3 .OR. (ndeg == 2 .AND. i /= iuniq) ) THEN
          WRITE(stdout,'(7X,A," = ",'//vfmt//',2X,"(degenerate)")') lab(i), v(i)
       ELSE
          WRITE(stdout,'(7X,A," = ",'//vfmt//',2X,"axis = (",3F10.6," )")') lab(i), v(i), ax(:,i)
       ENDIF
    ENDDO
    plane = .true.
    IF ( PRESENT(no_plane) ) plane = .not. no_plane
    IF ( ndeg == 2 .and. plane ) THEN
       WRITE(stdout,'(7X,"Degenerate plane: perpendicular to (",3F10.6," )")') ax(:,iuniq)
    ELSEIF ( ndeg == 3 ) THEN
       WRITE(stdout,'(7X,"All principal values degenerate (isotropic within tolerance)")')
    ENDIF
  END SUBROUTINE zfs_print_principal
  !
  !---------------------------------------------------------------------
  SUBROUTINE zfs_print_mae_classification( v, ax, ndeg, iuniq )
    !---------------------------------------------------------------------
    ! easy/hard directions from the eigenvalue structure of an MAE tensor
    ! (lowest energy = easy); the MAE barrier is E(max) - E(min)
    REAL(dp), INTENT(IN) :: v(3), ax(3,3)
    INTEGER,  INTENT(IN) :: ndeg, iuniq
    INTEGER :: imin, imax
    imin = MINLOC(v, 1)
    imax = MAXLOC(v, 1)
    IF ( ndeg == 3 ) THEN
       WRITE(stdout,'(7X,"No preferred anisotropy axis (isotropic within tolerance)")')
    ELSEIF ( ndeg == 2 .AND. v(iuniq) > MINVAL(v) ) THEN
       ! two degenerate lowest values: easy plane, unique hard axis
       WRITE(stdout,'(7X,"Easy plane : perpendicular to (",3F10.6," )")') ax(:,iuniq)
       WRITE(stdout,'(7X,"Hard axis  : (",3F10.6," )")') ax(:,iuniq)
    ELSEIF ( ndeg == 2 ) THEN
       ! two degenerate highest values: unique easy axis, hard plane
       WRITE(stdout,'(7X,"Easy axis  : (",3F10.6," )")') ax(:,iuniq)
       WRITE(stdout,'(7X,"Hard plane : perpendicular to (",3F10.6," )")') ax(:,iuniq)
    ELSE
       WRITE(stdout,'(7X,"Easy axis  : (",3F10.6," )")') ax(:,imin)
       WRITE(stdout,'(7X,"Hard axis  : (",3F10.6," )")') ax(:,imax)
    ENDIF
    WRITE(stdout,'(7X,"MAE barrier = E(max) - E(min) = ",F12.6," cm^-1")') v(imax) - v(imin)
  END SUBROUTINE zfs_print_mae_classification
  !
  !---------------------------------------------------------------------
  SUBROUTINE zfs_print_mae_oneline( lab, v, ax, ndeg, iuniq )
    !---------------------------------------------------------------------
    ! one-line easy direction and barrier of an MAE tensor (same rules as
    ! zfs_print_mae_classification)
    CHARACTER(len=*), INTENT(IN) :: lab
    REAL(dp), INTENT(IN) :: v(3), ax(3,3)
    INTEGER,  INTENT(IN) :: ndeg, iuniq
    REAL(dp) :: barrier
    barrier = MAXVAL(v) - MINVAL(v)
    IF ( ndeg == 3 ) THEN
       WRITE(stdout,'(7X,A," : isotropic (no preferred axis)")') lab
    ELSEIF ( ndeg == 2 .AND. v(iuniq) > MINVAL(v) ) THEN
       WRITE(stdout,'(7X,A," : barrier ",F12.6," cm^-1, easy plane perpendicular to (",3F10.6," )")') &
            lab, barrier, ax(:,iuniq)
    ELSEIF ( ndeg == 2 ) THEN
       WRITE(stdout,'(7X,A," : barrier ",F12.6," cm^-1, easy axis (",3F10.6," )")') &
            lab, barrier, ax(:,iuniq)
    ELSE
       WRITE(stdout,'(7X,A," : barrier ",F12.6," cm^-1, easy axis (",3F10.6," )")') &
            lab, barrier, ax(:,MINLOC(v,1))
    ENDIF
  END SUBROUTINE zfs_print_mae_oneline
  !
END MODULE zfs_output_module
