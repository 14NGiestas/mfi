module f77_lapack_unm2l
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNM2L.
!> Supports c, z.
!> See also: [[mfi_unm2l]], [[cunm2l]], [[zunm2l]].
interface f77_unm2l
!> Original interface for CUNM2L
!> See also: [[mfi_unm2l]], [[unm2l]].
!> CUNM2L multiplies a matrix by the orthogonal/unitary matrix Q
!> from a QL factorization (unblocked).
pure subroutine cunm2l(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
!> Original interface for ZUNM2L
!> See also: [[mfi_unm2l]], [[unm2l]].
!> ZUNM2L multiplies a matrix by the orthogonal/unitary matrix Q
!> from a QL factorization (unblocked).
pure subroutine zunm2l(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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

