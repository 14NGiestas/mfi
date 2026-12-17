module mfi_lapack_syevx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SYEVX.
!> Supports s, d.
!> See also:
!> [[f77_syevx:ssyevx]], [[f77_syevx:dsyevx]].
interface mfi_syevx
    module procedure :: mfi_ssyevx
    module procedure :: mfi_dsyevx
end interface

contains

!> Modern interface for [[f77_syevx:f77_syevx]].
!> See also: [[mfi_syevx]], [[f77_syevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric matrix, with `w` receiving the selected eigenvalues.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge. `uplo` selects the stored triangle (`'U'` by
!> default).
!>
!> `a` is overwritten. `info` follows the LAPACK convention; MFI's own
!> errors are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument). When `info` is absent only MFI's own errors abort the
!> program; LAPACK's positive warnings are discarded.
pure subroutine mfi_ssyevx(a, w, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL32
    integer(c_intptr_t) :: pa, pz
real(REAL32), intent(inout), target :: a(:,:)
    real(REAL32), intent(out) :: w(:)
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
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL32) :: local_vl, local_vu, local_abstol
    real(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL32) :: s_work(1), z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,1)
    lda = max(1,n)
    if (size(a,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ! Best-effort aliasing guard (compares the first element only):
        ! LAPACK destroys A before writing Z, so a==z silently corrupts Z.
        if (n > 0 .and. size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_ssyevx: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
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
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    if (present(z)) then
        call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, iwork, local_ifail, local_info)
    else
        call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                          ldz, s_work, lwork, iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, iwork, local_ifail, local_info)
        else
            call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                              ldz, work, lwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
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
        call mfi_error('f77_syevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syevx:f77_syevx]].
!> See also: [[mfi_syevx]], [[f77_syevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a real
!> symmetric matrix, with `w` receiving the selected eigenvalues.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found, `ifail` the indices
!> that failed to converge. `uplo` selects the stored triangle (`'U'` by
!> default).
!>
!> `a` is overwritten. `info` follows the LAPACK convention; MFI's own
!> errors are `-1000` (allocation failure) and `-1001` (invalid wrapper
!> argument). When `info` is absent only MFI's own errors abort the
!> program; LAPACK's positive warnings are discarded.
pure subroutine mfi_dsyevx(a, w, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL64
    integer(c_intptr_t) :: pa, pz
real(REAL64), intent(inout), target :: a(:,:)
    real(REAL64), intent(out) :: w(:)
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
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    integer :: local_m, local_il, local_iu
    real(REAL64) :: local_vl, local_vu, local_abstol
    real(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL64) :: s_work(1), z_dummy(1,1)
    logical :: owned_ifail
    work => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    local_m = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a,1)
    lda = max(1,n)
    if (size(a,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ! Best-effort aliasing guard (compares the first element only):
        ! LAPACK destroys A before writing Z, so a==z silently corrupts Z.
        if (n > 0 .and. size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_dsyevx: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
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
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    if (present(z)) then
        call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, iwork, local_ifail, local_info)
    else
        call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                          ldz, s_work, lwork, iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, iwork, local_ifail, local_info)
        else
            call f77_syevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z_dummy, &
                              ldz, work, lwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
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
        call mfi_error('f77_syevx', local_info)
    end if
end subroutine
end module

