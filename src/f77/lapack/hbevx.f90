module f77_lapack_hbevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for HBEVX.
!> Supports c, z.
!> See also: [[mfi_hbevx]], [[chbevx]], [[zhbevx]].
interface f77_hbevx
!> Original interface for CHBEVX
!> See also: [[mfi_hbevx]], [[hbevx]].
!> CHBEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian band matrix.
pure subroutine chbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         rwork, iwork, ifail, info)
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
    complex(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(out) :: q(ldq,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHBEVX
!> See also: [[mfi_hbevx]], [[hbevx]].
!> ZHBEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian band matrix.
pure subroutine zhbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         rwork, iwork, ifail, info)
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
    complex(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(out) :: q(ldq,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

