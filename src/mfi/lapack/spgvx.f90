module mfi_lapack_spgvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SPGVX.
!> Supports s, d.
!> See also:
!> [[f77_spgvx:sspgvx]], [[f77_spgvx:dspgvx]].
interface mfi_spgvx
    module procedure :: mfi_sspgvx
    module procedure :: mfi_dspgvx
end interface

contains

!> Modern interface for [[f77_spgvx:f77_spgvx]].
!> See also: [[mfi_spgvx]], [[f77_spgvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a
!> symmetric (or Hermitian) matrix in packed storage (`ap`, `n(n+1)/2`
!> elements and `n` derived from it, as in [[mfi_ppsv]]).
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge. `uplo` selects the packed triangle (`'U'` by
!> default). `ap` is overwritten.
!>
!> `itype` selects the problem: `1` for \( A x = \lambda B x \) (default),
!> `2` for \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \);
!> both `ap` and `bp` are overwritten.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sspgvx(ap, bp, w, itype, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: bp(:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL32), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer(int64) :: npack
    integer :: n, apn, ldz, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL32), pointer :: work(:)
    real(REAL32) :: z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    if (size(bp) < npack .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    if ((present(vl) .or. present(vu)) .and. (present(il) .or. present(iu))) then
        local_info = -1001
        goto 404
    else if (present(vl) .or. present(vu)) then
        range = 'V'
    else if (present(il) .or. present(iu)) then
        range = 'I'
    else
        range = 'A'
    end if
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    if (present(ifail)) then
        if (size(ifail) < n) then
            local_info = -1001
            goto 404
        end if
        local_ifail => ifail
    else
        allocate(local_ifail(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    end if
    allocate(iwork(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(work(max(1,8*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_spgvx(local_itype, jobz, range, local_uplo, n, ap, bp, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          work, iwork, local_ifail, local_info)
    else
        call f77_spgvx(local_itype, jobz, range, local_uplo, n, ap, bp, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                          ldz, work, iwork, local_ifail, local_info)
    end if

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spgvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spgvx:f77_spgvx]].
!> See also: [[mfi_spgvx]], [[f77_spgvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a
!> symmetric (or Hermitian) matrix in packed storage (`ap`, `n(n+1)/2`
!> elements and `n` derived from it, as in [[mfi_ppsv]]).
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge. `uplo` selects the packed triangle (`'U'` by
!> default). `ap` is overwritten.
!>
!> `itype` selects the problem: `1` for \( A x = \lambda B x \) (default),
!> `2` for \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \);
!> both `ap` and `bp` are overwritten.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dspgvx(ap, bp, w, itype, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: bp(:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL64), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer(int64) :: npack
    integer :: n, apn, ldz, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL64), pointer :: work(:)
    real(REAL64) :: z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    npack = int(n,int64)*(int(n,int64)+1)/2
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (index('UuLl', local_uplo) == 0 .or. local_itype < 1 .or. local_itype > 3) then
        local_info = -1001
        goto 404
    end if
    if (size(bp) < npack .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        jobz = 'V'
        ldz = max(1, size(z,1))
    else
        jobz = 'N'
        ldz = 1
    end if
    if ((present(vl) .or. present(vu)) .and. (present(il) .or. present(iu))) then
        local_info = -1001
        goto 404
    else if (present(vl) .or. present(vu)) then
        range = 'V'
    else if (present(il) .or. present(iu)) then
        range = 'I'
    else
        range = 'A'
    end if
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    if (present(ifail)) then
        if (size(ifail) < n) then
            local_info = -1001
            goto 404
        end if
        local_ifail => ifail
    else
        allocate(local_ifail(max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    end if
    allocate(iwork(max(1,5*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(work(max(1,8*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(z)) then
        call f77_spgvx(local_itype, jobz, range, local_uplo, n, ap, bp, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          work, iwork, local_ifail, local_info)
    else
        call f77_spgvx(local_itype, jobz, range, local_uplo, n, ap, bp, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                          ldz, work, iwork, local_ifail, local_info)
    end if

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spgvx', local_info)
    end if
end subroutine
end module

