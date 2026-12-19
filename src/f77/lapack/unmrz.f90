module f77_lapack_unmrz
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNMRZ.
!> Supports c, z.
!> See also: [[mfi_unmrz]], [[cunmrz]], [[zunmrz]].
interface f77_unmrz
!> Original interface for CUNMRZ
!> See also: [[mfi_unmrz]], [[unmrz]].
!> CUNMRZ multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization.
pure subroutine cunmrz(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZUNMRZ
!> See also: [[mfi_unmrz]], [[unmrz]].
!> ZUNMRZ multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization.
pure subroutine zunmrz(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

