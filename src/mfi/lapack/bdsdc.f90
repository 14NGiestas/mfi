module mfi_lapack_bdsdc
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for BDSDC.
!> Supports s, d.
!> See also:
!> [[f77_bdsdc:sbdsdc]], [[f77_bdsdc:dbdsdc]].
interface mfi_bdsdc
    module procedure :: mfi_sbdsdc
    module procedure :: mfi_dbdsdc
end interface

contains

!> Modern interface for [[f77_bdsdc:f77_bdsdc]].
!> See also: [[mfi_bdsdc]], [[f77_bdsdc]].
!> Computes the singular value decomposition of a real bidiagonal matrix
!> (diagonal `d`, off-diagonal `e`) using divide and conquer. `d` receives
!> the singular values (in no particular order) and `e` is overwritten.
!>
!> When `u` and/or `vt` (each at least `n x n`) are present, the singular
!> vectors are computed (the missing one is computed internally and
!> discarded). `uplo` selects the stored triangle (`'U'` by default).
!> The compact-`Q` variant (`compq='P'`) is not exposed.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument). When `info`
!> is absent only MFI's own errors abort the program; LAPACK's failures are
!> discarded.
pure subroutine mfi_sbdsdc(d, e, uplo, u, vt, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq
    integer :: n, ldu, ldvt, allocation_status, deallocation_status
    integer(int64) :: lw64
    real(REAL32), pointer :: work(:), pu(:,:), pvt(:,:)
    real(REAL32) :: q_small(1), u_small(1,1), vt_small(1,1)
    integer :: iq_small(1)
    integer, pointer :: iwork(:)
    pu => null()
    iwork => null()
    pvt => null()
    work => null()
    q_small = 0.0_wp
    u_small = 0.0_wp
    vt_small = 0.0_wp
    iq_small = 0
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    if (present(u) .or. present(vt)) then
        compq = 'I'
        if (present(u)) then
            if (n > 0 .and. (size(u,1) < n .or. size(u,2) < n)) then
                local_info = -1001
                goto 404
            end if
            pu => u
            ldu = max(1, size(u,1))
        else
            allocate(pu(max(1,n), max(1,n)), stat=allocation_status)
            if (allocation_status /= 0) then
                local_info = -1000
                goto 404
            end if
            ldu = max(1, n)
        end if
        if (present(vt)) then
            if (n > 0 .and. (size(vt,1) < n .or. size(vt,2) < n)) then
                local_info = -1001
                goto 404
            end if
            pvt => vt
            ldvt = max(1, size(vt,1))
        else
            allocate(pvt(max(1,n), max(1,n)), stat=allocation_status)
            if (allocation_status /= 0) then
                local_info = -1000
                goto 404
            end if
            ldvt = max(1, n)
        end if
        lw64 = 3_int64*n*n + 4_int64*n
    else
        compq = 'N'
        ldu = 1
        ldvt = 1
        lw64 = 4_int64*n
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (lw64 > int(huge(0), int64)) then
        local_info = -1000
        goto 404
    end if
    allocate(work(max(1,int(lw64))), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,8*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(u) .or. present(vt)) then
        call f77_bdsdc(local_uplo, compq, n, d, e, pu, ldu, pvt, ldvt, &
                          q_small, iq_small, work, iwork, local_info)
    else
        call f77_bdsdc(local_uplo, compq, n, d, e, u_small, ldu, vt_small, ldvt, &
                          q_small, iq_small, work, iwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(u) .and. associated(pu)) &
        deallocate(pu, stat=deallocation_status)
    if (.not. present(vt) .and. associated(pvt)) &
        deallocate(pvt, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsdc', local_info)
    end if
end subroutine
!> Modern interface for [[f77_bdsdc:f77_bdsdc]].
!> See also: [[mfi_bdsdc]], [[f77_bdsdc]].
!> Computes the singular value decomposition of a real bidiagonal matrix
!> (diagonal `d`, off-diagonal `e`) using divide and conquer. `d` receives
!> the singular values (in no particular order) and `e` is overwritten.
!>
!> When `u` and/or `vt` (each at least `n x n`) are present, the singular
!> vectors are computed (the missing one is computed internally and
!> discarded). `uplo` selects the stored triangle (`'U'` by default).
!> The compact-`Q` variant (`compq='P'`) is not exposed.
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument). When `info`
!> is absent only MFI's own errors abort the program; LAPACK's failures are
!> discarded.
pure subroutine mfi_dbdsdc(d, e, uplo, u, vt, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    character :: compq
    integer :: n, ldu, ldvt, allocation_status, deallocation_status
    integer(int64) :: lw64
    real(REAL64), pointer :: work(:), pu(:,:), pvt(:,:)
    real(REAL64) :: q_small(1), u_small(1,1), vt_small(1,1)
    integer :: iq_small(1)
    integer, pointer :: iwork(:)
    pu => null()
    iwork => null()
    pvt => null()
    work => null()
    q_small = 0.0_wp
    u_small = 0.0_wp
    vt_small = 0.0_wp
    iq_small = 0
    n = size(d)
    if (size(e) < n-1) then
        local_info = -1001
        goto 404
    end if
    if (present(u) .or. present(vt)) then
        compq = 'I'
        if (present(u)) then
            if (n > 0 .and. (size(u,1) < n .or. size(u,2) < n)) then
                local_info = -1001
                goto 404
            end if
            pu => u
            ldu = max(1, size(u,1))
        else
            allocate(pu(max(1,n), max(1,n)), stat=allocation_status)
            if (allocation_status /= 0) then
                local_info = -1000
                goto 404
            end if
            ldu = max(1, n)
        end if
        if (present(vt)) then
            if (n > 0 .and. (size(vt,1) < n .or. size(vt,2) < n)) then
                local_info = -1001
                goto 404
            end if
            pvt => vt
            ldvt = max(1, size(vt,1))
        else
            allocate(pvt(max(1,n), max(1,n)), stat=allocation_status)
            if (allocation_status /= 0) then
                local_info = -1000
                goto 404
            end if
            ldvt = max(1, n)
        end if
        lw64 = 3_int64*n*n + 4_int64*n
    else
        compq = 'N'
        ldu = 1
        ldvt = 1
        lw64 = 4_int64*n
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (lw64 > int(huge(0), int64)) then
        local_info = -1000
        goto 404
    end if
    allocate(work(max(1,int(lw64))), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,8*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    if (present(u) .or. present(vt)) then
        call f77_bdsdc(local_uplo, compq, n, d, e, pu, ldu, pvt, ldvt, &
                          q_small, iq_small, work, iwork, local_info)
    else
        call f77_bdsdc(local_uplo, compq, n, d, e, u_small, ldu, vt_small, ldvt, &
                          q_small, iq_small, work, iwork, local_info)
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (.not. present(u) .and. associated(pu)) &
        deallocate(pu, stat=deallocation_status)
    if (.not. present(vt) .and. associated(pvt)) &
        deallocate(pvt, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_bdsdc', local_info)
    end if
end subroutine
end module

