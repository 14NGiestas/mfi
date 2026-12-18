module mfi_lapack_gesvdx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GESVDX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesvdx:sgesvdx]], [[f77_gesvdx:dgesvdx]], [[f77_gesvdx:cgesvdx]], [[f77_gesvdx:zgesvdx]].
interface mfi_gesvdx
    module procedure :: mfi_sgesvdx
    module procedure :: mfi_dgesvdx
    module procedure :: mfi_cgesvdx
    module procedure :: mfi_zgesvdx
end interface

contains

!> Modern interface for [[f77_gesvdx:f77_gesvdx]].
!> See also: [[mfi_gesvdx]], [[f77_gesvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> general `m x n` matrix `a` (overwritten).
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error).
!>
!> `s` receives the selected singular values (descending). `u` (at least
!> `m x m`) and `vt` (at least `n x n`) return the left and right singular
!> vectors when present; `ns` reports the number found. `info` follows the
!> LAPACK convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_sgesvdx(a, s, vl, vu, il, iu, u, vt, ns, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    real(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt, range
    integer :: m, n, minmn, lda, ldu, ldvt, lwork, local_il, local_iu
    integer :: allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu
    integer :: local_ns
    real(REAL32), pointer :: work(:)
    integer, pointer :: iwork(:)
    real(REAL32), target :: u_dummy(1,1), vt_dummy(1,1)
    real(REAL32) :: s_work(1)
    work => null()
    iwork => null()
    local_ns = 0
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    if (present(u)) then
        if (size(u,1) < max(1,m) .or. size(u,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobu = 'V'
        ldu = max(1, size(u,1))
    else
        jobu = 'N'
        ldu = 1
    end if
    if (present(vt)) then
        if (size(vt,1) < max(1,n) .or. size(vt,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobvt = 'V'
        ldvt = max(1, size(vt,1))
    else
        jobvt = 'N'
        ldvt = 1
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
    if (present(iu)) then; local_iu = iu; else; local_iu = minmn; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = 0.0_wp; end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if

    allocate(iwork(max(1,12*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                      local_il, local_iu, local_ns, s, u_dummy, ldu, vt_dummy, &
                      ldvt, s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    block
        real(REAL32), pointer :: pu(:,:), pvt(:,:)
        if (present(u)) then
            pu => u
        else
            pu => u_dummy
        end if
        if (present(vt)) then
            pvt => vt
        else
            pvt => vt_dummy
        end if
        call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, pu, ldu, pvt, ldvt, &
                          work, lwork, iwork, local_info)
    end block

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvdx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvdx:f77_gesvdx]].
!> See also: [[mfi_gesvdx]], [[f77_gesvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> general `m x n` matrix `a` (overwritten).
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error).
!>
!> `s` receives the selected singular values (descending). `u` (at least
!> `m x m`) and `vt` (at least `n x n`) return the left and right singular
!> vectors when present; `ns` reports the number found. `info` follows the
!> LAPACK convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_dgesvdx(a, s, vl, vu, il, iu, u, vt, ns, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    real(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt, range
    integer :: m, n, minmn, lda, ldu, ldvt, lwork, local_il, local_iu
    integer :: allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu
    integer :: local_ns
    real(REAL64), pointer :: work(:)
    integer, pointer :: iwork(:)
    real(REAL64), target :: u_dummy(1,1), vt_dummy(1,1)
    real(REAL64) :: s_work(1)
    work => null()
    iwork => null()
    local_ns = 0
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    if (present(u)) then
        if (size(u,1) < max(1,m) .or. size(u,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobu = 'V'
        ldu = max(1, size(u,1))
    else
        jobu = 'N'
        ldu = 1
    end if
    if (present(vt)) then
        if (size(vt,1) < max(1,n) .or. size(vt,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobvt = 'V'
        ldvt = max(1, size(vt,1))
    else
        jobvt = 'N'
        ldvt = 1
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
    if (present(iu)) then; local_iu = iu; else; local_iu = minmn; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = 0.0_wp; end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if

    allocate(iwork(max(1,12*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                      local_il, local_iu, local_ns, s, u_dummy, ldu, vt_dummy, &
                      ldvt, s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    block
        real(REAL64), pointer :: pu(:,:), pvt(:,:)
        if (present(u)) then
            pu => u
        else
            pu => u_dummy
        end if
        if (present(vt)) then
            pvt => vt
        else
            pvt => vt_dummy
        end if
        call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, pu, ldu, pvt, ldvt, &
                          work, lwork, iwork, local_info)
    end block

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvdx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvdx:f77_gesvdx]].
!> See also: [[mfi_gesvdx]], [[f77_gesvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> general `m x n` matrix `a` (overwritten).
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error).
!>
!> `s` receives the selected singular values (descending). `u` (at least
!> `m x m`) and `vt` (at least `n x n`) return the left and right singular
!> vectors when present; `ns` reports the number found. `info` follows the
!> LAPACK convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_cgesvdx(a, s, vl, vu, il, iu, u, vt, ns, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    complex(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt, range
    integer :: m, n, minmn, lda, ldu, ldvt, lwork, local_il, local_iu
    integer :: allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu
    integer :: local_ns
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    complex(REAL32), target :: u_dummy(1,1), vt_dummy(1,1)
    complex(REAL32) :: s_work(1)
    work => null()
    iwork => null()
    rwork => null()
    local_ns = 0
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    if (present(u)) then
        if (size(u,1) < max(1,m) .or. size(u,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobu = 'V'
        ldu = max(1, size(u,1))
    else
        jobu = 'N'
        ldu = 1
    end if
    if (present(vt)) then
        if (size(vt,1) < max(1,n) .or. size(vt,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobvt = 'V'
        ldvt = max(1, size(vt,1))
    else
        jobvt = 'N'
        ldvt = 1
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
    if (present(iu)) then; local_iu = iu; else; local_iu = minmn; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = 0.0_wp; end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if

    allocate(iwork(max(1,12*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        ! LAPACK requires LRWORK >= minmn*(minmn*2 + 15*minmn)
        if (17_int64*minmn*minmn > int(huge(0), int64)) then
            allocation_status = 1
        else
            allocate(rwork(max(1, 17*minmn*minmn)), stat=allocation_status)
        end if
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                      local_il, local_iu, local_ns, s, u_dummy, ldu, vt_dummy, &
                      ldvt, s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    block
        complex(REAL32), pointer :: pu(:,:), pvt(:,:)
        if (present(u)) then
            pu => u
        else
            pu => u_dummy
        end if
        if (present(vt)) then
            pvt => vt
        else
            pvt => vt_dummy
        end if
        call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, pu, ldu, pvt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    end block

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvdx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvdx:f77_gesvdx]].
!> See also: [[mfi_gesvdx]], [[f77_gesvdx]].
!> Computes selected singular values and, optionally, singular vectors of a
!> general `m x n` matrix `a` (overwritten).
!>
!> The selection follows LAPACK's `range`: all singular values by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th singular values when `il`/`iu` are given (giving
!> both kinds of bounds is an error).
!>
!> `s` receives the selected singular values (descending). `u` (at least
!> `m x m`) and `vt` (at least `n x n`) return the left and right singular
!> vectors when present; `ns` reports the number found. `info` follows the
!> LAPACK convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument).
pure subroutine mfi_zgesvdx(a, s, vl, vu, il, iu, u, vt, ns, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(in),  optional :: vl, vu
    integer,     intent(in),  optional :: il, iu
    complex(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    integer,     intent(out), optional :: ns
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt, range
    integer :: m, n, minmn, lda, ldu, ldvt, lwork, local_il, local_iu
    integer :: allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu
    integer :: local_ns
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    complex(REAL64), target :: u_dummy(1,1), vt_dummy(1,1)
    complex(REAL64) :: s_work(1)
    work => null()
    iwork => null()
    rwork => null()
    local_ns = 0
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    if (present(u)) then
        if (size(u,1) < max(1,m) .or. size(u,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobu = 'V'
        ldu = max(1, size(u,1))
    else
        jobu = 'N'
        ldu = 1
    end if
    if (present(vt)) then
        if (size(vt,1) < max(1,n) .or. size(vt,2) < minmn) then
            local_info = -1001
            goto 404
        end if
        jobvt = 'V'
        ldvt = max(1, size(vt,1))
    else
        jobvt = 'N'
        ldvt = 1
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
    if (present(iu)) then; local_iu = iu; else; local_iu = minmn; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = 0.0_wp; end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if

    allocate(iwork(max(1,12*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        ! LAPACK requires LRWORK >= minmn*(minmn*2 + 15*minmn)
        if (17_int64*minmn*minmn > int(huge(0), int64)) then
            allocation_status = 1
        else
            allocate(rwork(max(1, 17*minmn*minmn)), stat=allocation_status)
        end if
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                      local_il, local_iu, local_ns, s, u_dummy, ldu, vt_dummy, &
                      ldvt, s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    block
        complex(REAL64), pointer :: pu(:,:), pvt(:,:)
        if (present(u)) then
            pu => u
        else
            pu => u_dummy
        end if
        if (present(vt)) then
            pvt => vt
        else
            pvt => vt_dummy
        end if
        call f77_gesvdx(jobu, jobvt, range, m, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_ns, s, pu, ldu, pvt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    end block

    ! Error handling
 404 continue
    if (present(ns)) ns = local_ns
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvdx', local_info)
    end if
end subroutine
end module

