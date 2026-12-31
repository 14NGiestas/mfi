module f77_lapack_disna
    use iso_fortran_env
    implicit none

!> Generic old style interface for DISNA.
!> Supports s, d.
!> See also: [[mfi_disna]], [[sdisna]], [[ddisna]].
interface f77_disna
!> Original interface for SDISNA
!> See also: [[mfi_disna]], [[disna]].
!> SDISNA computes reciprocal condition numbers for eigenvectors / singular vectors.
pure subroutine sdisna(job, m, n, d, sep, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    integer, intent(in) :: m
    integer, intent(in) :: n
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(out) :: sep(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DDISNA
!> See also: [[mfi_disna]], [[disna]].
!> DDISNA computes reciprocal condition numbers for eigenvectors / singular vectors.
pure subroutine ddisna(job, m, n, d, sep, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    integer, intent(in) :: m
    integer, intent(in) :: n
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(out) :: sep(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

