module f77_lapack_ung2l
    use iso_fortran_env
    implicit none

!> Generic old style interface for UNG2L.
!> Supports c, z.
!> See also: [[mfi_ung2l]], [[cung2l]], [[zung2l]].
interface f77_ung2l
!> Original interface for CUNG2L
!> See also: [[mfi_ung2l]], [[ung2l]].
!> CUNG2L generates the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked).
pure subroutine cung2l(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(in) :: tau(*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZUNG2L
!> See also: [[mfi_ung2l]], [[ung2l]].
!> ZUNG2L generates the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked).
pure subroutine zung2l(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(in) :: tau(*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
end subroutine
end interface
end module

