module f77_lapack_hseqr
    use iso_fortran_env
    implicit none

!> Generic old style interface for HSEQR.
!> Supports s, d, c, z.
!> See also: [[mfi_hseqr]], [[shseqr]], [[dhseqr]], [[chseqr]], [[zhseqr]].
interface f77_hseqr
!> Original interface for SHSEQR
!> See also: [[mfi_hseqr]], [[hseqr]].
!> SHSEQR computes the eigenvalues and Schur factorization of an
!> upper Hessenberg matrix.
pure subroutine shseqr(job, compz, n, ilo, ihi, h, ldh, wr, wi, z, ldz, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: h(ldh,*)
    real(REAL32), intent(inout) :: z(ldz,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: wr(*)
    real(REAL32), intent(out) :: wi(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DHSEQR
!> See also: [[mfi_hseqr]], [[hseqr]].
!> DHSEQR computes the eigenvalues and Schur factorization of an
!> upper Hessenberg matrix.
pure subroutine dhseqr(job, compz, n, ilo, ihi, h, ldh, wr, wi, z, ldz, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: h(ldh,*)
    real(REAL64), intent(inout) :: z(ldz,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: wr(*)
    real(REAL64), intent(out) :: wi(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CHSEQR
!> See also: [[mfi_hseqr]], [[hseqr]].
!> CHSEQR computes the eigenvalues and Schur factorization of an
!> upper Hessenberg matrix.
pure subroutine chseqr(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: compz
    complex(REAL32), intent(inout) :: h(ldh,*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHSEQR
!> See also: [[mfi_hseqr]], [[hseqr]].
!> ZHSEQR computes the eigenvalues and Schur factorization of an
!> upper Hessenberg matrix.
pure subroutine zhseqr(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: compz
    complex(REAL64), intent(inout) :: h(ldh,*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
end interface
end module

