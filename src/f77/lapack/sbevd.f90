module f77_lapack_sbevd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBEVD.
!> Supports s, d.
!> See also: [[mfi_sbevd]], [[ssbevd]], [[dsbevd]].
interface f77_sbevd
!> Original interface for SSBEVD
!> See also: [[mfi_sbevd]], [[sbevd]].
!> SSBEVD computes all eigenvalues and, optionally, eigenvectors
!> of a symmetric (or Hermitian) band matrix using divide and conquer.
pure subroutine ssbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBEVD
!> See also: [[mfi_sbevd]], [[sbevd]].
!> DSBEVD computes all eigenvalues and, optionally, eigenvectors
!> of a symmetric (or Hermitian) band matrix using divide and conquer.
pure subroutine dsbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: ldab
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

