module f77_lapack_hpsv
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPSV.
!> Supports c, z.
!> See also: [[mfi_hpsv]], [[chpsv]], [[zhpsv]].
interface f77_hpsv
!> Original interface for CHPSV
!> See also: [[mfi_hpsv]], [[hpsv]].
!> CHPSV solves a Hermitian indefinite system of linear equations
!> in packed storage.
pure subroutine chpsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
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
!> Original interface for ZHPSV
!> See also: [[mfi_hpsv]], [[hpsv]].
!> ZHPSV solves a Hermitian indefinite system of linear equations
!> in packed storage.
pure subroutine zhpsv(uplo, n, nrhs, ap, ipiv, b, ldb, info)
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

