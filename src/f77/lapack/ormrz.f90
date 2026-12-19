module f77_lapack_ormrz
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMRZ.
!> Supports s, d.
!> See also: [[mfi_ormrz]], [[sormrz]], [[dormrz]].
interface f77_ormrz
!> Original interface for SORMRZ
!> See also: [[mfi_ormrz]], [[ormrz]].
!> SORMRZ multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization.
pure subroutine sormrz(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORMRZ
!> See also: [[mfi_ormrz]], [[ormrz]].
!> DORMRZ multiplies a matrix by the orthogonal/unitary matrix Q
!> from an RZ factorization.
pure subroutine dormrz(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
end interface
end module

