module f77_lapack_hesv
    use iso_fortran_env
    implicit none

!> Generic old style interface for HESV.
!> Supports c, z.
!> See also: [[mfi_hesv]], [[chesv]], [[zhesv]].
interface f77_hesv
!> Original interface for CHESV
!> See also: [[mfi_hesv]], [[hesv]].
!> CHESV computes the solution to a system of linear equations
!> \( A X = B \), where A is a Hermitian indefinite matrix.
pure subroutine chesv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHESV
!> See also: [[mfi_hesv]], [[hesv]].
!> ZHESV computes the solution to a system of linear equations
!> \( A X = B \), where A is a Hermitian indefinite matrix.
pure subroutine zhesv(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
end module

