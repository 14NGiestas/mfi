module f77_lapack_ppsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for PPSV.
!> Supports s, d, c, z.
!> See also: [[mfi_ppsv]], [[sppsv]], [[dppsv]], [[cppsv]], [[zppsv]].
interface f77_ppsv
!> Original interface for SPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> SPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine sppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for DPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> DPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine dppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for CPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> CPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine cppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZPPSV
!> See also: [[mfi_ppsv]], [[ppsv]].
!> ZPPSV solves a positive definite system of linear equations
!> in packed storage.
pure subroutine zppsv(uplo, n, nrhs, ap, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

