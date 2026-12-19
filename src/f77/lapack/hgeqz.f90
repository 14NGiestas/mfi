module f77_lapack_hgeqz
    use iso_fortran_env
    implicit none

!> Generic old style interface for HGEQZ.
!> Supports s, d, c, z.
!> See also: [[mfi_hgeqz]], [[shgeqz]], [[dhgeqz]], [[chgeqz]], [[zhgeqz]].
interface f77_hgeqz
!> Original interface for SHGEQZ
!> See also: [[mfi_hgeqz]], [[hgeqz]].
!> SHGEQZ computes eigenvalues and, optionally, the generalized
!> Schur form of a matrix pair already reduced to Hessenberg-triangular
!> form.
pure subroutine shgeqz(job, compq, compz, n, ilo, ihi, h, ldh, t, ldt, alphar, alphai, beta, &
                         q, ldq, z, ldz, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: compq
    character, intent(in) :: compz
    real(REAL32), intent(inout) :: h(ldh,*)
    real(REAL32), intent(inout) :: t(ldt,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: alphar(*)
    real(REAL32), intent(out) :: alphai(*)
    real(REAL32), intent(out) :: beta(*)
    real(REAL32), intent(inout) :: q(ldq,*)
    real(REAL32), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DHGEQZ
!> See also: [[mfi_hgeqz]], [[hgeqz]].
!> DHGEQZ computes eigenvalues and, optionally, the generalized
!> Schur form of a matrix pair already reduced to Hessenberg-triangular
!> form.
pure subroutine dhgeqz(job, compq, compz, n, ilo, ihi, h, ldh, t, ldt, alphar, alphai, beta, &
                         q, ldq, z, ldz, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: compq
    character, intent(in) :: compz
    real(REAL64), intent(inout) :: h(ldh,*)
    real(REAL64), intent(inout) :: t(ldt,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: alphar(*)
    real(REAL64), intent(out) :: alphai(*)
    real(REAL64), intent(out) :: beta(*)
    real(REAL64), intent(inout) :: q(ldq,*)
    real(REAL64), intent(inout) :: z(ldz,*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CHGEQZ
!> See also: [[mfi_hgeqz]], [[hgeqz]].
!> CHGEQZ computes eigenvalues and, optionally, the generalized
!> Schur form of a matrix pair already reduced to Hessenberg-triangular
!> form.
pure subroutine chgeqz(job, compq, compz, n, ilo, ihi, h, ldh, t, ldt, alpha, beta, &
                         q, ldq, z, ldz, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: job
    character, intent(in) :: compq
    character, intent(in) :: compz
    complex(REAL32), intent(inout) :: h(ldh,*)
    complex(REAL32), intent(inout) :: t(ldt,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: alpha(*)
    complex(REAL32), intent(out) :: beta(*)
    complex(REAL32), intent(inout) :: q(ldq,*)
    complex(REAL32), intent(inout) :: z(ldz,*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHGEQZ
!> See also: [[mfi_hgeqz]], [[hgeqz]].
!> ZHGEQZ computes eigenvalues and, optionally, the generalized
!> Schur form of a matrix pair already reduced to Hessenberg-triangular
!> form.
pure subroutine zhgeqz(job, compq, compz, n, ilo, ihi, h, ldh, t, ldt, alpha, beta, &
                         q, ldq, z, ldz, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: job
    character, intent(in) :: compq
    character, intent(in) :: compz
    complex(REAL64), intent(inout) :: h(ldh,*)
    complex(REAL64), intent(inout) :: t(ldt,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: alpha(*)
    complex(REAL64), intent(out) :: beta(*)
    complex(REAL64), intent(inout) :: q(ldq,*)
    complex(REAL64), intent(inout) :: z(ldz,*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: ilo
    integer, intent(in) :: ihi
    integer, intent(in) :: ldh
    integer, intent(in) :: ldt
    integer, intent(in) :: ldq
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
end subroutine
end interface
end module

