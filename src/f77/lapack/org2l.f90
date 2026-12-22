module f77_lapack_org2l
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORG2L.
!> Supports s, d.
!> See also: [[mfi_org2l]], [[sorg2l]], [[dorg2l]].
interface f77_org2l
!> Original interface for SORG2L
!> See also: [[mfi_org2l]], [[org2l]].
!> SORG2L generates the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked).
pure subroutine sorg2l(m, n, k, a, lda, tau, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: tau(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
end subroutine
!> Original interface for DORG2L
!> See also: [[mfi_org2l]], [[org2l]].
!> DORG2L generates the orthogonal/unitary matrix Q from a QL
!> factorization (unblocked).
pure subroutine dorg2l(m, n, k, a, lda, tau, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: tau(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
end subroutine
end interface
end module

