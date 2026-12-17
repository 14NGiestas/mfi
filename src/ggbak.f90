module f77_lapack_ggbak
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGBAK.
!> Supports s, d, c, z.
!> See also: [[mfi_ggbak]], [[sggbak]], [[dggbak]], [[cggbak]], [[zggbak]].
interface f77_ggbak
!> Original interface for SGGBAK
!> See also: [[mfi_ggbak]], [[ggbak]].
!> SGGBAK forms the eigenvectors of a pair of matrices balanced by ?ggbal.
pure subroutine sggbak(job, side, n, ilo, ihi, lscale, rscale, m, v, ldv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL32), intent(in) :: lscale(*)
    real(REAL32), intent(in) :: rscale(*)
    real(REAL32), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for DGGBAK
!> See also: [[mfi_ggbak]], [[ggbak]].
!> DGGBAK forms the eigenvectors of a pair of matrices balanced by ?ggbal.
pure subroutine dggbak(job, side, n, ilo, ihi, lscale, rscale, m, v, ldv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL64), intent(in) :: lscale(*)
    real(REAL64), intent(in) :: rscale(*)
    real(REAL64), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for CGGBAK
!> See also: [[mfi_ggbak]], [[ggbak]].
!> CGGBAK forms the eigenvectors of a pair of matrices balanced by ?ggbal.
pure subroutine cggbak(job, side, n, ilo, ihi, lscale, rscale, m, v, ldv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL32), intent(in) :: lscale(*)
    real(REAL32), intent(in) :: rscale(*)
    complex(REAL32), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for ZGGBAK
!> See also: [[mfi_ggbak]], [[ggbak]].
!> ZGGBAK forms the eigenvectors of a pair of matrices balanced by ?ggbal.
pure subroutine zggbak(job, side, n, ilo, ihi, lscale, rscale, m, v, ldv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL64), intent(in) :: lscale(*)
    real(REAL64), intent(in) :: rscale(*)
    complex(REAL64), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
end interface
end module

