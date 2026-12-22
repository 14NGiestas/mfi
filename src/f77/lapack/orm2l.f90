module f77_lapack_orm2l
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORM2L.
!> Supports s, d.
!> See also: [[mfi_orm2l]], [[sorm2l]], [[dorm2l]].
interface f77_orm2l
!> Original interface for SORM2L
!> See also: [[mfi_orm2l]], [[orm2l]].
!> SORM2L multiplies a matrix by the orthogonal/unitary matrix Q
!> from a QL factorization (unblocked).
pure subroutine sorm2l(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(in) :: tau(*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
!> Original interface for DORM2L
!> See also: [[mfi_orm2l]], [[orm2l]].
!> DORM2L multiplies a matrix by the orthogonal/unitary matrix Q
!> from a QL factorization (unblocked).
pure subroutine dorm2l(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(in) :: tau(*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
end interface
end module

