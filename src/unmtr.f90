module f77_lapack_unmtr
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNMTR.
!> Supports c, z.
!> See also: [[mfi_unmtr]], [[cunmtr]], [[zunmtr]].
interface f77_unmtr
!> Original interface for CUNMTR
!> See also: [[mfi_unmtr]], [[unmtr]].
!> CUNMTR multiplies a matrix by the orthogonal/unitary Q from
!> the tridiagonal reduction ?sytrd/?hetrd.
pure subroutine cunmtr(side, uplo, trans, m, n, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: uplo
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: tau(*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNMTR
!> See also: [[mfi_unmtr]], [[unmtr]].
!> ZUNMTR multiplies a matrix by the orthogonal/unitary Q from
!> the tridiagonal reduction ?sytrd/?hetrd.
pure subroutine zunmtr(side, uplo, trans, m, n, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: uplo
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: tau(*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

