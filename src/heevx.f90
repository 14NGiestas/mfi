module mfi_lapack_heevx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HEEVX.
!> Supports c, z.
!> See also:
!> [[f77_heevx:cheevx]], [[f77_heevx:zheevx]].
interface mfi_heevx
    module procedure :: mfi_cheevx
    module procedure :: mfi_zheevx
end interface

contains

!> Modern interface for [[f77_heevx:f77_heevx]].
!> See also: [[mfi_heevx]], [[f77_heevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors
!> of a complex Hermitian matrix.
!>
!> `a` is overwritten. `z` must not alias `a` (LAPACK destroys `a` before
!> writing `z`, which silently corrupts the selected eigenvectors). The
!> alias check is best-effort: it compares the first element's address, so
!> overlapping sections or strided views may go undetected.
pure subroutine mfi_cheevx(a, w, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL32
    integer(c_intptr_t) :: pa, pz
    complex(REAL32), intent(inout), target :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character(len=1), intent(in), optional :: uplo
    complex(REAL32),      intent(out), optional, target :: z(:,:)
    real(REAL32),      intent(in), optional :: vl, vu, abstol
    integer,          intent(in), optional :: il, iu
    integer,          intent(out), optional :: m, info
    integer, intent(out), optional, target :: ifail(:)
    complex(REAL32),      pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    integer,       pointer :: iwork(:), local_ifail(:)
    complex(REAL32)      :: s_work(1)
    real(REAL32) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    logical :: owned_ifail
    character(1) :: jobz, range
    character(len=1) :: local_uplo
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer :: local_il, local_iu
    integer :: local_m, local_info
    work => null()
    rwork => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a, 1)
    ! Best-effort aliasing guard (compares the first element only):
    ! LAPACK destroys A before writing Z, so a==z silently corrupts the
    ! selected eigenvectors.
    if (present(z)) then
        if (n > 0 .and. size(a,1) > 0 .and. size(a,2) > 0 .and. &
            size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_cheevx: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
        end if
    end if
    lda = max(1, n)
    if (present(z)) then
        jobz = 'V'
        ldz = max(1, size(z, 1))
    else
        jobz = 'N'
        ldz = 1
    end if
    IF((PRESENT(vl).OR.PRESENT(vu)).AND.(PRESENT(il).OR.PRESENT(iu))) THEN
        local_info=-1001; GOTO 404
    ELSEIF((PRESENT(vl).OR.PRESENT(vu))) THEN
        range = 'V'
    ELSEIF((PRESENT(il).OR.PRESENT(iu))) THEN
        range = 'I'
    ELSE
        range = 'A'
    ENDIF
    ! Always provide ifail — LAPACK writes n elements to it
    IF(PRESENT(ifail)) THEN
        local_ifail => ifail
    ELSE
        allocate(local_ifail(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    ENDIF
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    allocation_status = 0
    lwork = -1
    if (present(z)) then
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    else
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404
    lwork  = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(7*n), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(5*n), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        else
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail) deallocate(local_ifail, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevx:f77_heevx]].
!> See also: [[mfi_heevx]], [[f77_heevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors
!> of a complex Hermitian matrix.
!>
!> `a` is overwritten. `z` must not alias `a` (LAPACK destroys `a` before
!> writing `z`, which silently corrupts the selected eigenvectors). The
!> alias check is best-effort: it compares the first element's address, so
!> overlapping sections or strided views may go undetected.
pure subroutine mfi_zheevx(a, w, uplo, vl, vu, il, iu, abstol, z, m, ifail, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL64
    integer(c_intptr_t) :: pa, pz
    complex(REAL64), intent(inout), target :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character(len=1), intent(in), optional :: uplo
    complex(REAL64),      intent(out), optional, target :: z(:,:)
    real(REAL64),      intent(in), optional :: vl, vu, abstol
    integer,          intent(in), optional :: il, iu
    integer,          intent(out), optional :: m, info
    integer, intent(out), optional, target :: ifail(:)
    complex(REAL64),      pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    integer,       pointer :: iwork(:), local_ifail(:)
    complex(REAL64)      :: s_work(1)
    real(REAL64) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    logical :: owned_ifail
    character(1) :: jobz, range
    character(len=1) :: local_uplo
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer :: local_il, local_iu
    integer :: local_m, local_info
    work => null()
    rwork => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a, 1)
    ! Best-effort aliasing guard (compares the first element only):
    ! LAPACK destroys A before writing Z, so a==z silently corrupts the
    ! selected eigenvectors.
    if (present(z)) then
        if (n > 0 .and. size(a,1) > 0 .and. size(a,2) > 0 .and. &
            size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_zheevx: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
        end if
    end if
    lda = max(1, n)
    if (present(z)) then
        jobz = 'V'
        ldz = max(1, size(z, 1))
    else
        jobz = 'N'
        ldz = 1
    end if
    IF((PRESENT(vl).OR.PRESENT(vu)).AND.(PRESENT(il).OR.PRESENT(iu))) THEN
        local_info=-1001; GOTO 404
    ELSEIF((PRESENT(vl).OR.PRESENT(vu))) THEN
        range = 'V'
    ELSEIF((PRESENT(il).OR.PRESENT(iu))) THEN
        range = 'I'
    ELSE
        range = 'A'
    ENDIF
    ! Always provide ifail — LAPACK writes n elements to it
    IF(PRESENT(ifail)) THEN
        local_ifail => ifail
    ELSE
        allocate(local_ifail(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    ENDIF
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    allocation_status = 0
    lwork = -1
    if (present(z)) then
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    else
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404
    lwork  = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(7*n), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(5*n), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        else
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail) deallocate(local_ifail, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevx', local_info)
    end if
end subroutine
end module

