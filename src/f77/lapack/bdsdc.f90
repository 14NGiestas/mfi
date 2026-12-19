module f77_lapack_bdsdc
    use iso_fortran_env
    implicit none

!> Generic old style interface for BDSDC.
!> Supports s, d.
!> See also: [[mfi_bdsdc]], [[sbdsdc]], [[dbdsdc]].
interface f77_bdsdc
!> Original interface for SBDSDC
!> See also: [[mfi_bdsdc]], [[bdsdc]].
!> SBDSDC computes the singular value decomposition of a real
!> bidiagonal matrix using divide and conquer.
pure subroutine sbdsdc(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: q(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iq(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DBDSDC
!> See also: [[mfi_bdsdc]], [[bdsdc]].
!> DBDSDC computes the singular value decomposition of a real
!> bidiagonal matrix using divide and conquer.
pure subroutine dbdsdc(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: compq
    integer, intent(in) :: n
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: q(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iq(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

