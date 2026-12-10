module f77_lapack_pbcon
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBCON.
!> Supports s, d, c, z.
!> See also: [[mfi_pbcon]], [[spbcon]], [[dpbcon]], [[cpbcon]], [[zpbcon]].
interface f77_pbcon
!> Original interface for SPBCON
!> See also: [[mfi_pbcon]], [[pbcon]].
!> SPBCON estimates the reciprocal condition number of a positive
!> definite band matrix using the Cholesky factorization from ?pbtrf.
pure subroutine spbcon(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for DPBCON
!> See also: [[mfi_pbcon]], [[pbcon]].
!> DPBCON estimates the reciprocal condition number of a positive
!> definite band matrix using the Cholesky factorization from ?pbtrf.
pure subroutine dpbcon(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for CPBCON
!> See also: [[mfi_pbcon]], [[pbcon]].
!> CPBCON estimates the reciprocal condition number of a positive
!> definite band matrix using the Cholesky factorization from ?pbtrf.
pure subroutine cpbcon(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
!> Original interface for ZPBCON
!> See also: [[mfi_pbcon]], [[pbcon]].
!> ZPBCON estimates the reciprocal condition number of a positive
!> definite band matrix using the Cholesky factorization from ?pbtrf.
pure subroutine zpbcon(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
end subroutine
end interface
end module

