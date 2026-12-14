module f77_lapack_gehd2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEHD2.
!> Supports s, d, c, z.
!> See also: [[mfi_gehd2]], [[sgehd2]], [[dgehd2]], [[cgehd2]], [[zgehd2]].
interface f77_gehd2
!> Original interface for SGEHD2
!> See also: [[mfi_gehd2]], [[gehd2]].
!> SGEHD2 reduces a general matrix to upper Hessenberg form
!> (unblocked).
pure subroutine sgehd2(n, ilo, ihi, a, lda, tau, work, info)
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
end subroutine
!> Original interface for DGEHD2
!> See also: [[mfi_gehd2]], [[gehd2]].
!> DGEHD2 reduces a general matrix to upper Hessenberg form
!> (unblocked).
pure subroutine dgehd2(n, ilo, ihi, a, lda, tau, work, info)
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
end subroutine
!> Original interface for CGEHD2
!> See also: [[mfi_gehd2]], [[gehd2]].
!> CGEHD2 reduces a general matrix to upper Hessenberg form
!> (unblocked).
pure subroutine cgehd2(n, ilo, ihi, a, lda, tau, work, info)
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
end subroutine
!> Original interface for ZGEHD2
!> See also: [[mfi_gehd2]], [[gehd2]].
!> ZGEHD2 reduces a general matrix to upper Hessenberg form
!> (unblocked).
pure subroutine zgehd2(n, ilo, ihi, a, lda, tau, work, info)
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
end subroutine
end interface
end module

