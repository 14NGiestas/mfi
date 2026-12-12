module f77_lapack_gebal
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEBAL.
!> Supports s, d, c, z.
!> See also: [[mfi_gebal]], [[sgebal]], [[dgebal]], [[cgebal]], [[zgebal]].
interface f77_gebal
!> Original interface for SGEBAL
!> See also: [[mfi_gebal]], [[gebal]].
!> SGEBAL balances a general matrix by permuting and scaling it.
pure subroutine sgebal(job, n, a, lda, ilo, ihi, scale, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: scale(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGEBAL
!> See also: [[mfi_gebal]], [[gebal]].
!> DGEBAL balances a general matrix by permuting and scaling it.
pure subroutine dgebal(job, n, a, lda, ilo, ihi, scale, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: scale(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGEBAL
!> See also: [[mfi_gebal]], [[gebal]].
!> CGEBAL balances a general matrix by permuting and scaling it.
pure subroutine cgebal(job, n, a, lda, ilo, ihi, scale, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: scale(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGEBAL
!> See also: [[mfi_gebal]], [[gebal]].
!> ZGEBAL balances a general matrix by permuting and scaling it.
pure subroutine zgebal(job, n, a, lda, ilo, ihi, scale, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: scale(*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

