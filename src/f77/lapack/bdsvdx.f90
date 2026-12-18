module f77_lapack_bdsvdx
    use iso_fortran_env
    implicit none

!> Generic old style interface for BDSVDX.
!> Supports s, d.
!> See also: [[mfi_bdsvdx]], [[sbdsvdx]], [[dbdsvdx]].
interface f77_bdsvdx
!> Original interface for SBDSVDX
!> See also: [[mfi_bdsvdx]], [[bdsvdx]].
!> SBDSVDX computes selected singular values and, optionally,
!> singular vectors of a real bidiagonal matrix (the vectors are returned
!> stacked as `[U; V]` in `z`, which needs `2*N` rows).
pure subroutine sbdsvdx(uplo, jobz, range, n, d, e, vl, vu, il, iu, ns, s, z, &
                         ldz, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(inout) :: e(*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DBDSVDX
!> See also: [[mfi_bdsvdx]], [[bdsvdx]].
!> DBDSVDX computes selected singular values and, optionally,
!> singular vectors of a real bidiagonal matrix (the vectors are returned
!> stacked as `[U; V]` in `z`, which needs `2*N` rows).
pure subroutine dbdsvdx(uplo, jobz, range, n, d, e, vl, vu, il, iu, ns, s, z, &
                         ldz, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: jobz
    character, intent(in) :: range
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(inout) :: e(*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

