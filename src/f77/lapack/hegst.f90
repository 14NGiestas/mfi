module f77_lapack_hegst
    use iso_fortran_env
    implicit none

!> Generic old style interface for HEGST.
!> Supports c, z.
!> See also: [[mfi_hegst]], [[chegst]], [[zhegst]].
interface f77_hegst
!> Original interface for CHEGST
!> See also: [[mfi_hegst]], [[hegst]].
!> CHEGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form.
pure subroutine chegst(itype, uplo, n, a, lda, b, ldb, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHEGST
!> See also: [[mfi_hegst]], [[hegst]].
!> ZHEGST reduces a symmetric/Hermitian positive-definite
!> generalized eigenproblem to standard form.
pure subroutine zhegst(itype, uplo, n, a, lda, b, ldb, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    integer, intent(out) :: info
end subroutine
end interface
end module

