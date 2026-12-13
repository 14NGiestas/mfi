module f77_lapack_gebak
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEBAK.
!> Supports s, d, c, z.
!> See also: [[mfi_gebak]], [[sgebak]], [[dgebak]], [[cgebak]], [[zgebak]].
interface f77_gebak
!> Original interface for SGEBAK
!> See also: [[mfi_gebak]], [[gebak]].
!> SGEBAK forms the eigenvectors of a balanced matrix by
!> back-transforming them.
pure subroutine sgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL32), intent(in) :: scale(*)
    real(REAL32), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for DGEBAK
!> See also: [[mfi_gebak]], [[gebak]].
!> DGEBAK forms the eigenvectors of a balanced matrix by
!> back-transforming them.
pure subroutine dgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL64), intent(in) :: scale(*)
    real(REAL64), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for CGEBAK
!> See also: [[mfi_gebak]], [[gebak]].
!> CGEBAK forms the eigenvectors of a balanced matrix by
!> back-transforming them.
pure subroutine cgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL32), intent(in) :: scale(*)
    complex(REAL32), intent(inout) :: v(ldv,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: m
    integer, intent(in) :: ldv
end subroutine
!> Original interface for ZGEBAK
!> See also: [[mfi_gebak]], [[gebak]].
!> ZGEBAK forms the eigenvectors of a balanced matrix by
!> back-transforming them.
pure subroutine zgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: side
    real(REAL64), intent(in) :: scale(*)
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

