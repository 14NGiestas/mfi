module mfi_lapack_stevr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for STEVR.
!> Supports s, d.
!> See also:
!> [[f77_stevr:sstevr]], [[f77_stevr:dstevr]].
interface mfi_stevr
    module procedure :: mfi_sstevr
    module procedure :: mfi_dstevr
end interface

contains

!> Modern interface for [[f77_stevr:f77_stevr]].
!> See also: [[mfi_stevr]], [[f77_stevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix (MRRR algorithm), where `d` holds the `n`
!> diagonal and `e` the `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `isuppz` (at least
!> `2*max(1,n)`) the support of each eigenvector (LAPACK only sets it
!> when eigenvectors are computed for the full spectrum, so it is
!> documented as best-effort).
!>
!> `d` and `e` may be rescaled by LAPACK. `info` follows the LAPACK
!> convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument). When `info` is absent only MFI's
!> own errors abort the program; LAPACK's positive info is discarded.
pure subroutine mfi_sstevr(d, e, w, vl, vu, il, iu, abstol, z, m, isuppz, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out) :: w(:)
    real(REAL32), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL32), intent(out), optional :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: isuppz(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, lwork, liwork, local_il, local_iu, allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer :: local_m
    logical :: owned_isuppz
    real(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:), local_isuppz(:)
    real(REAL32) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    work => null()
    iwork => null()
    local_isuppz => null()
    owned_isuppz = .false.
    local_m = 0
    n = size(d)
    if (size(e) < n-1 .or. size(w) < n) then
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
    if (present(isuppz)) then
        if (size(isuppz) < 2*max(1,n)) then
            local_info = -1001
            goto 404
        end if
        local_isuppz => isuppz
    else
        allocate(local_isuppz(2*max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_isuppz = .true.
    end if

    ! Retrieve work array sizes
    lwork = -1
    liwork = -1
    call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, local_iu, &
                      local_abstol, local_m, w, z_dummy, ldz, local_isuppz, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                              local_iu, local_abstol, local_m, w, z, ldz, &
                              local_isuppz, work, lwork, iwork, liwork, local_info)
        else
            call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                              local_iu, local_abstol, local_m, w, z_dummy, ldz, &
                              local_isuppz, work, lwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_isuppz .and. associated(local_isuppz)) &
        deallocate(local_isuppz, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stevr:f77_stevr]].
!> See also: [[mfi_stevr]], [[f77_stevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix (MRRR algorithm), where `d` holds the `n`
!> diagonal and `e` the `n-1` off-diagonal elements.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `isuppz` (at least
!> `2*max(1,n)`) the support of each eigenvector (LAPACK only sets it
!> when eigenvectors are computed for the full spectrum, so it is
!> documented as best-effort).
!>
!> `d` and `e` may be rescaled by LAPACK. `info` follows the LAPACK
!> convention; MFI's own errors are `-1000` (allocation failure) and
!> `-1001` (invalid wrapper argument). When `info` is absent only MFI's
!> own errors abort the program; LAPACK's positive info is discarded.
pure subroutine mfi_dstevr(d, e, w, vl, vu, il, iu, abstol, z, m, isuppz, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out) :: w(:)
    real(REAL64), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    real(REAL64), intent(out), optional :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: isuppz(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, ldz, lwork, liwork, local_il, local_iu, allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer :: local_m
    logical :: owned_isuppz
    real(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:), local_isuppz(:)
    real(REAL64) :: s_work(1), z_dummy(1,1)
    integer :: s_iwork(1)
    work => null()
    iwork => null()
    local_isuppz => null()
    owned_isuppz = .false.
    local_m = 0
    n = size(d)
    if (size(e) < n-1 .or. size(w) < n) then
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
    if (present(isuppz)) then
        if (size(isuppz) < 2*max(1,n)) then
            local_info = -1001
            goto 404
        end if
        local_isuppz => isuppz
    else
        allocate(local_isuppz(2*max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_isuppz = .true.
    end if

    ! Retrieve work array sizes
    lwork = -1
    liwork = -1
    call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, local_iu, &
                      local_abstol, local_m, w, z_dummy, ldz, local_isuppz, &
                      s_work, lwork, s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404

    ! LAPACK stores the queried sizes as reals: add a margin so that
    ! single-precision rounding cannot make them one element too short
    lwork = max(1, int(real(s_work(1), wp)) + 16)
    liwork = max(1, s_iwork(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(liwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                              local_iu, local_abstol, local_m, w, z, ldz, &
                              local_isuppz, work, lwork, iwork, liwork, local_info)
        else
            call f77_stevr(jobz, range, n, d, e, local_vl, local_vu, local_il, &
                              local_iu, local_abstol, local_m, w, z_dummy, ldz, &
                              local_isuppz, work, lwork, iwork, liwork, local_info)
        end if
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_isuppz .and. associated(local_isuppz)) &
        deallocate(local_isuppz, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_stevr', local_info)
    end if
end subroutine
end module

