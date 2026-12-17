module f77_lapack_sbevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBEVX.
!> Supports s, d.
!> See also: [[mfi_sbevx]], [[ssbevx]], [[dsbevx]].
interface f77_sbevx
!> Original interface for SSBEVX
!> See also: [[mfi_sbevx]], [[sbevx]].
!> SSBEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian band matrix.
pure subroutine ssbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: q(ldq,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBEVX
!> See also: [[mfi_sbevx]], [[sbevx]].
!> DSBEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian band matrix.
pure subroutine dsbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldq
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: q(ldq,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

