module mfi_lapack_hbgvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HBGVX.
!> Supports c, z.
!> See also:
!> [[f77_hbgvx:chbgvx]], [[f77_hbgvx:zhbgvx]].
interface mfi_hbgvx
    module procedure :: mfi_chbgvx
    module procedure :: mfi_zhbgvx
end interface

contains

!> Modern interface for [[f77_hbgvx:f77_hbgvx]].
!> See also: [[mfi_hbgvx]], [[f77_hbgvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of the
!> generalized symmetric/Hermitian-definite eigenproblem
!> \( A x = \lambda B x \), with `A` and `B` both in band storage.
!>
!> `ab` holds `A` as `(ka+1, n)` with `ka = size(ab,1)-1` and `bb` holds the
!> positive definite `B` as `(kb+1, n)` with `kb = size(bb,1)-1`
!> (`kb <= ka`); both are overwritten. The selection follows LAPACK's
!> `range`: all eigenvalues by default, the half-open interval `(vl, vu]`
!> when `vl`/`vu` are given, or the `il`-th through `iu`-th eigenvalues
!> when `il`/`iu` are given (giving both kinds of bounds is an error).
!> `z` (at least `n x n`) returns the eigenvectors when present, `q`
!> (at least `n x n`, only together with `z`, and distinct from it) the
!> orthogonal reduction matrix, `m` the number found and `ifail` the
!> indices that failed to converge. `uplo` selects the stored triangle
!> (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_chbgvx(ab, bb, w, uplo, vl, vu, il, iu, abstol, q, z, m, ifail, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: bb(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    complex(REAL32), intent(out), optional, target :: q(:,:), z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, kd, lkb, ldab, ldbb, ldq, ldz, local_il, local_iu, allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer :: local_m
    complex(REAL32), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32), target :: q_dummy(1,1), z_dummy(1,1)
    complex(REAL32), pointer :: pq(:,:), pz(:,:), local_q(:,:)
    logical :: owned_ifail
    work => null()
    local_ifail => null()
    iwork => null()
    pq => null()
    pz => null()
    local_q => null()
    owned_ifail = .false.
    rwork => null()
    local_m = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    lkb = size(bb,1) - 1
    ldbb = max(1,size(bb,1))
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0 .or. lkb < 0 .or. lkb > kd) then
        local_info = -1001
        goto 404
    end if
    if (size(bb,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q) .and. .not. present(z)) then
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
    if (present(q)) then
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        pq => q
        ldq = max(1, size(q,1))
    else if (present(z)) then
        ! LAPACK requires LDQ >= n when eigenvectors are requested, and Q
        ! is used after Z has been written, so it needs its own storage
        allocate(local_q(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        pq => local_q
        ldq = max(1, n)
    else
        pq => q_dummy
        ldq = 1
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
    allocate(work(max(1,7*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        allocate(rwork(max(1,7*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        pz => z
    else
        pz => z_dummy
    end if

    call f77_hbgvx(jobz, range, local_uplo, n, kd, lkb, ab, ldab, bb, ldbb, pq, ldq, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, local_m, &
                      w, pz, ldz, work, rwork, iwork, local_ifail, local_info)

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (associated(local_q)) deallocate(local_q, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hbgvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hbgvx:f77_hbgvx]].
!> See also: [[mfi_hbgvx]], [[f77_hbgvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of the
!> generalized symmetric/Hermitian-definite eigenproblem
!> \( A x = \lambda B x \), with `A` and `B` both in band storage.
!>
!> `ab` holds `A` as `(ka+1, n)` with `ka = size(ab,1)-1` and `bb` holds the
!> positive definite `B` as `(kb+1, n)` with `kb = size(bb,1)-1`
!> (`kb <= ka`); both are overwritten. The selection follows LAPACK's
!> `range`: all eigenvalues by default, the half-open interval `(vl, vu]`
!> when `vl`/`vu` are given, or the `il`-th through `iu`-th eigenvalues
!> when `il`/`iu` are given (giving both kinds of bounds is an error).
!> `z` (at least `n x n`) returns the eigenvectors when present, `q`
!> (at least `n x n`, only together with `z`, and distinct from it) the
!> orthogonal reduction matrix, `m` the number found and `ifail` the
!> indices that failed to converge. `uplo` selects the stored triangle
!> (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zhbgvx(ab, bb, w, uplo, vl, vu, il, iu, abstol, q, z, m, ifail, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: bb(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    complex(REAL64), intent(out), optional, target :: q(:,:), z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, kd, lkb, ldab, ldbb, ldq, ldz, local_il, local_iu, allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer :: local_m
    complex(REAL64), pointer :: work(:)
    integer,     pointer :: iwork(:), local_ifail(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64), target :: q_dummy(1,1), z_dummy(1,1)
    complex(REAL64), pointer :: pq(:,:), pz(:,:), local_q(:,:)
    logical :: owned_ifail
    work => null()
    local_ifail => null()
    iwork => null()
    pq => null()
    pz => null()
    local_q => null()
    owned_ifail = .false.
    rwork => null()
    local_m = 0
    n = size(ab,2)
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    lkb = size(bb,1) - 1
    ldbb = max(1,size(bb,1))
    allocation_status = 0
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. kd < 0 .or. lkb < 0 .or. lkb > kd) then
        local_info = -1001
        goto 404
    end if
    if (size(bb,2) < n .or. size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(q) .and. .not. present(z)) then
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
    if (present(q)) then
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        pq => q
        ldq = max(1, size(q,1))
    else if (present(z)) then
        ! LAPACK requires LDQ >= n when eigenvectors are requested, and Q
        ! is used after Z has been written, so it needs its own storage
        allocate(local_q(max(1,n), max(1,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        pq => local_q
        ldq = max(1, n)
    else
        pq => q_dummy
        ldq = 1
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
    allocate(work(max(1,7*n)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(iwork(max(1,5*n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        allocate(rwork(max(1,7*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        pz => z
    else
        pz => z_dummy
    end if

    call f77_hbgvx(jobz, range, local_uplo, n, kd, lkb, ab, ldab, bb, ldbb, pq, ldq, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, local_m, &
                      w, pz, ldz, work, rwork, iwork, local_ifail, local_info)

    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (associated(local_q)) deallocate(local_q, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hbgvx', local_info)
    end if
end subroutine
end module

