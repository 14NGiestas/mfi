module f77_lapack_ggbal
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGBAL.
!> Supports s, d, c, z.
!> See also: [[mfi_ggbal]], [[sggbal]], [[dggbal]], [[cggbal]], [[zggbal]].
interface f77_ggbal
!> Original interface for SGGBAL
!> See also: [[mfi_ggbal]], [[ggbal]].
!> SGGBAL balances a pair of general matrices (A,B).
pure subroutine sggbal(job, n, a, lda, b, ldb, ilo, ihi, lscale, rscale, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    real(REAL32), intent(out) :: lscale(*)
    real(REAL32), intent(out) :: rscale(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGGBAL
!> See also: [[mfi_ggbal]], [[ggbal]].
!> DGGBAL balances a pair of general matrices (A,B).
pure subroutine dggbal(job, n, a, lda, b, ldb, ilo, ihi, lscale, rscale, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    real(REAL64), intent(out) :: lscale(*)
    real(REAL64), intent(out) :: rscale(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGGBAL
!> See also: [[mfi_ggbal]], [[ggbal]].
!> CGGBAL balances a pair of general matrices (A,B).
pure subroutine cggbal(job, n, a, lda, b, ldb, ilo, ihi, lscale, rscale, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    real(REAL32), intent(out) :: lscale(*)
    real(REAL32), intent(out) :: rscale(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGGBAL
!> See also: [[mfi_ggbal]], [[ggbal]].
!> ZGGBAL balances a pair of general matrices (A,B).
pure subroutine zggbal(job, n, a, lda, b, ldb, ilo, ihi, lscale, rscale, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    integer, intent(out) :: ilo
    integer, intent(out) :: ihi
    real(REAL64), intent(out) :: lscale(*)
    real(REAL64), intent(out) :: rscale(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

