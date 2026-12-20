module f77_lapack_trsna
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRSNA.
!> Supports s, d, c, z.
!> See also: [[mfi_trsna]], [[strsna]], [[dtrsna]], [[ctrsna]], [[ztrsna]].
interface f77_trsna
!> Original interface for STRSNA
!> See also: [[mfi_trsna]], [[trsna]].
!> STRSNA estimates reciprocal condition numbers for eigenvalues
!> and/or eigenvectors of a matrix in Schur form.
pure subroutine strsna(job, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, s, sep, mm, m, &
                         work, ldwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: howmny
    logical, intent(in) :: select(*)
    real(REAL32), intent(in) :: t(ldt,*)
    real(REAL32), intent(in) :: vl(ldvl,*)
    real(REAL32), intent(in) :: vr(ldvr,*)
    real(REAL32), intent(inout) :: work(ldwork,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: sep(*)
    integer, intent(out) :: iwork(*)
    integer, intent(in) :: mm
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: ldwork
end subroutine
!> Original interface for DTRSNA
!> See also: [[mfi_trsna]], [[trsna]].
!> DTRSNA estimates reciprocal condition numbers for eigenvalues
!> and/or eigenvectors of a matrix in Schur form.
pure subroutine dtrsna(job, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, s, sep, mm, m, &
                         work, ldwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: howmny
    logical, intent(in) :: select(*)
    real(REAL64), intent(in) :: t(ldt,*)
    real(REAL64), intent(in) :: vl(ldvl,*)
    real(REAL64), intent(in) :: vr(ldvr,*)
    real(REAL64), intent(inout) :: work(ldwork,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: sep(*)
    integer, intent(out) :: iwork(*)
    integer, intent(in) :: mm
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: ldwork
end subroutine
!> Original interface for CTRSNA
!> See also: [[mfi_trsna]], [[trsna]].
!> CTRSNA estimates reciprocal condition numbers for eigenvalues
!> and/or eigenvectors of a matrix in Schur form.
pure subroutine ctrsna(job, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, s, sep, mm, m, &
                         work, ldwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: howmny
    logical, intent(in) :: select(*)
    complex(REAL32), intent(in) :: t(ldt,*)
    complex(REAL32), intent(in) :: vl(ldvl,*)
    complex(REAL32), intent(in) :: vr(ldvr,*)
    complex(REAL32), intent(inout) :: work(ldwork,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: sep(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(in) :: mm
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: ldwork
end subroutine
!> Original interface for ZTRSNA
!> See also: [[mfi_trsna]], [[trsna]].
!> ZTRSNA estimates reciprocal condition numbers for eigenvalues
!> and/or eigenvectors of a matrix in Schur form.
pure subroutine ztrsna(job, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, s, sep, mm, m, &
                         work, ldwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: howmny
    logical, intent(in) :: select(*)
    complex(REAL64), intent(in) :: t(ldt,*)
    complex(REAL64), intent(in) :: vl(ldvl,*)
    complex(REAL64), intent(in) :: vr(ldvr,*)
    complex(REAL64), intent(inout) :: work(ldwork,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: sep(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(in) :: mm
    integer, intent(out) :: m
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ldt
    integer, intent(in) :: ldvl
    integer, intent(in) :: ldvr
    integer, intent(in) :: ldwork
end subroutine
end interface
end module

