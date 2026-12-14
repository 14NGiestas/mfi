module f77_lapack_gehrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEHRD.
!> Supports s, d, c, z.
!> See also: [[mfi_gehrd]], [[sgehrd]], [[dgehrd]], [[cgehrd]], [[zgehrd]].
interface f77_gehrd
!> Original interface for SGEHRD
!> See also: [[mfi_gehrd]], [[gehrd]].
!> SGEHRD reduces a general matrix to upper Hessenberg form.
pure subroutine sgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEHRD
!> See also: [[mfi_gehrd]], [[gehrd]].
!> DGEHRD reduces a general matrix to upper Hessenberg form.
pure subroutine dgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEHRD
!> See also: [[mfi_gehrd]], [[gehrd]].
!> CGEHRD reduces a general matrix to upper Hessenberg form.
pure subroutine cgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEHRD
!> See also: [[mfi_gehrd]], [[gehrd]].
!> ZGEHRD reduces a general matrix to upper Hessenberg form.
pure subroutine zgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

