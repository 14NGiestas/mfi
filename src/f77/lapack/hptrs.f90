module f77_lapack_hptrs
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPTRS.
!> Supports c, z.
!> See also: [[mfi_hptrs]], [[chptrs]], [[zhptrs]].
interface f77_hptrs
!> Original interface for CHPTRS
!> See also: [[mfi_hptrs]], [[hptrs]].
!> CHPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine chptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
!> Original interface for ZHPTRS
!> See also: [[mfi_hptrs]], [[hptrs]].
!> ZHPTRS solves a symmetric indefinite system in packed storage
!> using the factorization computed by ?sptrf.
pure subroutine zhptrs(uplo, n, nrhs, ap, ipiv, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(in) :: ap(*)
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
end subroutine
end interface
end module

