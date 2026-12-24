module f77_lapack_orml2
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORML2.
!> Supports s, d.
!> See also: [[mfi_orml2]], [[sorml2]], [[dorml2]].
interface f77_orml2
!> Original interface for SORML2
!> See also: [[mfi_orml2]], [[orml2]].
!> SORML2 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an LQ factorization (unblocked).
pure subroutine sorml2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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
!> Original interface for DORML2
!> See also: [[mfi_orml2]], [[orml2]].
!> DORML2 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an LQ factorization (unblocked).
pure subroutine dorml2(side, trans, m, n, k, a, lda, tau, c, ldc, work, info)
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

