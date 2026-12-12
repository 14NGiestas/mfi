module f77_lapack_ormhr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORMHR.
!> Supports s, d.
!> See also: [[mfi_ormhr]], [[sormhr]], [[dormhr]].
interface f77_ormhr
!> Original interface for SORMHR
!> See also: [[mfi_ormhr]], [[ormhr]].
!> SORMHR multiplies a matrix by the orthogonal/unitary Q from
!> the Hessenberg reduction ?gehrd.
pure subroutine sormhr(side, trans, m, n, ilo, ihi, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: tau(*)
    real(REAL32), intent(inout) :: c(ldc,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORMHR
!> See also: [[mfi_ormhr]], [[ormhr]].
!> DORMHR multiplies a matrix by the orthogonal/unitary Q from
!> the Hessenberg reduction ?gehrd.
pure subroutine dormhr(side, trans, m, n, ilo, ihi, a, lda, tau, c, ldc, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: side
    character, intent(in) :: trans
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: tau(*)
    real(REAL64), intent(inout) :: c(ldc,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: ldc
    integer, intent(in) :: lwork
end subroutine
end interface
end module

