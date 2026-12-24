module f77_lapack_unml2
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNML2.
!> Supports c, z.
!> See also: [[mfi_unml2]], [[cunml2]], [[zunml2]].
interface f77_unml2
!> Original interface for CUNML2
!> See also: [[mfi_unml2]], [[unml2]].
!> CUNML2 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an LQ factorization (unblocked).
pure subroutine cunml2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(in) :: tau(*)
    complex(REAL32), intent(inout) :: c(ldc,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
!> Original interface for ZUNML2
!> See also: [[mfi_unml2]], [[unml2]].
!> ZUNML2 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an LQ factorization (unblocked).
pure subroutine zunml2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(in) :: tau(*)
    complex(REAL64), intent(inout) :: c(ldc,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
end interface
end module

