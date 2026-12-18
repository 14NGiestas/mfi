module f77_lapack_hptri
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPTRI.
!> Supports c, z.
!> See also: [[mfi_hptri]], [[chptri]], [[zhptri]].
interface f77_hptri
!> Original interface for CHPTRI
!> See also: [[mfi_hptri]], [[hptri]].
!> CHPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine chptri(uplo, n, ap, ipiv, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHPTRI
!> See also: [[mfi_hptri]], [[hptri]].
!> ZHPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine zhptri(uplo, n, ap, ipiv, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

