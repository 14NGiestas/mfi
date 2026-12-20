module f77_lapack_ormr3
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMR3.
!> Supports s, d.
!> See also: [[mfi_ormr3]], [[sormr3]], [[dormr3]].
interface f77_ormr3
!> Original interface for SORMR3
!> See also: [[mfi_ormr3]], [[ormr3]].
!> SORMR3 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization (unblocked).
pure subroutine sormr3(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
!> Original interface for DORMR3
!> See also: [[mfi_ormr3]], [[ormr3]].
!> DORMR3 multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization (unblocked).
pure subroutine dormr3(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: l
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
end subroutine
end interface
end module

