module f77_lapack_orgbr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGBR.
!> Supports s, d.
!> See also: [[mfi_orgbr]], [[sorgbr]], [[dorgbr]].
interface f77_orgbr
!> Original interface for SORGBR
!> See also: [[mfi_orgbr]], [[orgbr]].
!> SORGBR generates one of the real orthogonal / complex unitary
!> matrices Q or P from the bidiagonal reduction ?gebrd.
pure subroutine sorgbr(vect, m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: vect
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORGBR
!> See also: [[mfi_orgbr]], [[orgbr]].
!> DORGBR generates one of the real orthogonal / complex unitary
!> matrices Q or P from the bidiagonal reduction ?gebrd.
pure subroutine dorgbr(vect, m, n, k, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: vect
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: k
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

