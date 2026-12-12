module f77_lapack_orghr
    use iso_fortran_env
    implicit none

!> Generic old style interface for ORGHR.
!> Supports s, d.
!> See also: [[mfi_orghr]], [[sorghr]], [[dorghr]].
interface f77_orghr
!> Original interface for SORGHR
!> See also: [[mfi_orghr]], [[orghr]].
!> SORGHR generates the orthogonal/unitary matrix Q from the
!> Hessenberg reduction ?gehrd.
pure subroutine sorghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DORGHR
!> See also: [[mfi_orghr]], [[orghr]].
!> DORGHR generates the orthogonal/unitary matrix Q from the
!> Hessenberg reduction ?gehrd.
pure subroutine dorghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

