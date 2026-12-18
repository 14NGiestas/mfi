module mfi_lapack_hegvx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HEGVX.
!> Supports c, z.
!> See also:
!> [[f77_hegvx:chegvx]], [[f77_hegvx:zhegvx]].
interface mfi_hegvx
    module procedure :: mfi_chegvx
    module procedure :: mfi_zhegvx
end interface

contains

!> Modern interface for [[f77_hegvx:f77_hegvx]].
!> See also: [[mfi_hegvx]], [[f77_hegvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of the
!> symmetric/Hermitian generalized eigenproblem \( A x = \lambda B x \),
!> with `w` receiving the selected eigenvalues.
!>
!> `itype` is `1` for \( A x = \lambda B x \) (default), `2` for
!> \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \). `a` and `b`
!> are both overwritten.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found and `ifail` the
!> indices that failed to converge. `uplo` selects the stored triangle
!> (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_chegvx(a, b, w, itype, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL32), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    complex(REAL32), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, lda, ldb, ldz, lwork, local_il, local_iu, allocation_status, deallocation_status
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer :: local_m
    complex(REAL32), pointer :: work(:)
    integer,     pointer :: local_ifail(:)
    integer,     pointer :: iwork(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    complex(REAL32), target :: z_dummy(1,1)
    complex(REAL32), pointer :: pz(:,:)
    logical :: owned_ifail
    work => null()
    local_ifail => null()
    pz => null()
    owned_ifail = .false.
    iwork => null()
    rwork => null()
    local_m = 0
    n = size(a,1)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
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
    if (size(a,2) < n .or. size(b,1) < n .or. size(b,2) < n .or. size(w) < n) then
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

    ! Retrieve work array size
    lwork = -1
    call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, local_m, &
                      w, pz, ldz, s_work, lwork, rwork, iwork, local_ifail, &
                      local_info)
    local_m = 0
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, z, ldz, work, lwork, rwork, iwork, &
                              local_ifail, local_info)
        else
            call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, z_dummy, ldz, work, lwork, rwork, iwork, &
                              local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegvx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hegvx:f77_hegvx]].
!> See also: [[mfi_hegvx]], [[f77_hegvx]].
!> Computes selected eigenvalues and, optionally, eigenvectors of the
!> symmetric/Hermitian generalized eigenproblem \( A x = \lambda B x \),
!> with `w` receiving the selected eigenvalues.
!>
!> `itype` is `1` for \( A x = \lambda B x \) (default), `2` for
!> \( A B x = \lambda x \) and `3` for \( B A x = \lambda x \). `a` and `b`
!> are both overwritten.
!>
!> The selection follows LAPACK's `range`: all eigenvalues by default,
!> the half-open interval `(vl, vu]` when `vl`/`vu` are given, or the
!> `il`-th through `iu`-th eigenvalues when `il`/`iu` are given (giving
!> both kinds of bounds is an error). `z` (at least `n x n`) returns the
!> eigenvectors when present, `m` the number found and `ifail` the
!> indices that failed to converge. `uplo` selects the stored triangle
!> (`'U'` by default).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zhegvx(a, b, w, itype, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: uplo
    character :: local_uplo
    real(REAL64), intent(in),  optional :: vl, vu, abstol
    integer,     intent(in),  optional :: il, iu
    complex(REAL64), intent(out), optional, target :: z(:,:)
    integer,     intent(out), optional :: m
    integer,     intent(out), optional, target :: ifail(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobz, range
    integer :: n, lda, ldb, ldz, lwork, local_il, local_iu, allocation_status, deallocation_status
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer :: local_m
    complex(REAL64), pointer :: work(:)
    integer,     pointer :: local_ifail(:)
    integer,     pointer :: iwork(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    complex(REAL64), target :: z_dummy(1,1)
    complex(REAL64), pointer :: pz(:,:)
    logical :: owned_ifail
    work => null()
    local_ifail => null()
    pz => null()
    owned_ifail = .false.
    iwork => null()
    rwork => null()
    local_m = 0
    n = size(a,1)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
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
    if (size(a,2) < n .or. size(b,1) < n .or. size(b,2) < n .or. size(w) < n) then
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

    ! Retrieve work array size
    lwork = -1
    call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, local_m, &
                      w, pz, ldz, s_work, lwork, rwork, iwork, local_ifail, &
                      local_info)
    local_m = 0
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)) + 16)
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, z, ldz, work, lwork, rwork, iwork, &
                              local_ifail, local_info)
        else
            call f77_hegvx(local_itype, jobz, range, local_uplo, n, a, lda, b, ldb, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, z_dummy, ldz, work, lwork, rwork, iwork, &
                              local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    ! Error handling
 404 continue
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail .and. associated(local_ifail)) &
        deallocate(local_ifail, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegvx', local_info)
    end if
end subroutine
end module

