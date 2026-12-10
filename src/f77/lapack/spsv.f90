module f77_lapack_spsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPSV.
!> Supports s, d, c, z.
!> See also: [[mfi_spsv]], [[sspsv]], [[dspsv]], [[cspsv]], [[zspsv]].
interface f77_spsv
!> Original interface for SSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> SSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine sspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> DSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine dspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> CSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine cspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZSPSV
!> See also: [[mfi_spsv]], [[spsv]].
!> ZSPSV solves a symmetric indefinite system of linear equations
!> in packed storage.
pure subroutine zspsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

