module f77_lapack_geev
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEEV.
!> Supports s, d, c, z.
!> See also: [[mfi_geev]], [[sgeev]], [[dgeev]], [[cgeev]], [[zgeev]].
interface f77_geev
!> Original interface for SGEEV
!> See also: [[mfi_geev]], [[geev]].
!> SGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine sgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: wr(*)
    real(REAL32), intent(out) :: wi(*)
    real(REAL32), intent(out) :: vl(ldvl,*)
    real(REAL32), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEEV
!> See also: [[mfi_geev]], [[geev]].
!> DGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: wr(*)
    real(REAL64), intent(out) :: wi(*)
    real(REAL64), intent(out) :: vl(ldvl,*)
    real(REAL64), intent(out) :: vr(ldvr,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEEV
!> See also: [[mfi_geev]], [[geev]].
!> CGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine cgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: vl(ldvl,*)
    complex(REAL32), intent(out) :: vr(ldvr,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEEV
!> See also: [[mfi_geev]], [[geev]].
!> ZGEEV computes eigenvalues and, optionally, left and/or
!> right eigenvectors of a general matrix.
pure subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobvl
    character, intent(in) :: jobvr
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: vl(ldvl,*)
    complex(REAL64), intent(out) :: vr(ldvr,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: lwork
end subroutine
end interface
end module

