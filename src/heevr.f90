module mfi_lapack_heevr
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for HEEVR.
!> Supports c, z.
!> See also:
!> [[f77_heevr:cheevr]], [[f77_heevr:zheevr]].
interface mfi_heevr
    module procedure :: mfi_cheevr
    module procedure :: mfi_zheevr
end interface

contains

!> Modern interface for [[f77_heevr:f77_heevr]].
!> See also: [[mfi_heevr]], [[f77_heevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix using RRR.
!>
!> `a` is overwritten. `z` must not alias `a` (LAPACK destroys `a` before
!> writing `z`). The alias check is best-effort: it compares the first
!> element's address, so overlapping sections or strided views may go
!> undetected.
pure subroutine mfi_cheevr(a, w, jobz, uplo, range, vl, vu, il, iu, abstol, m, z, isuppz, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL32
    integer(c_intptr_t) :: pa, pz
    complex(REAL32), intent(inout), target :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32),      intent(out), optional, target :: z(:,:)
    integer,           intent(out), optional, target :: isuppz(:)
    integer,           intent(out), optional :: m
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: range
    character :: local_range
    real(REAL32), intent(in), optional :: vl
    real(REAL32) :: local_vl
    real(REAL32), intent(in), optional :: vu
    real(REAL32) :: local_vu
    real(REAL32), intent(in), optional :: abstol
    real(REAL32) :: local_abstol
    integer, intent(in), optional :: il
    integer :: local_il
    integer, intent(in), optional :: iu
    integer :: local_iu
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32),      pointer :: work(:), local_z(:,:)
    real(REAL32),      pointer :: rwork(:)
    integer,           pointer :: iwork(:), local_isuppz(:)
    complex(REAL32)      :: s_work(1)
    real(REAL32) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, lrwork, liwork, allocation_status, deallocation_status
    integer :: local_m
    complex(REAL32), target :: l_z(1,1)
    integer, target :: l_isuppz(2*size(a,1))  ! Default size for isuppz when not present
    work => null()
    rwork => null()
    iwork => null()
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(range)) then
        local_range = range
    else
        local_range = 'A'
    end if
    if (present(vl)) then
        local_vl = vl
    else
        local_vl = 0.0_wp
    end if
    if (present(vu)) then
        local_vu = vu
    else
        local_vu = 0.0_wp
    end if
    if (present(il)) then
        local_il = il
    else
        local_il = 1
    end if
    if (present(iu)) then
        local_iu = iu
    else
        local_iu = size(a,1)
    end if
    if (present(abstol)) then
        local_abstol = abstol
    else
        local_abstol = 0.0_wp
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    ! Best-effort aliasing guard (compares the first element only):
    ! LAPACK destroys A before writing Z, so a==z silently corrupts the
    ! selected eigenvectors.
    if (present(z)) then
        if (n > 0 .and. size(a,1) > 0 .and. size(a,2) > 0 .and. &
            size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_cheevr: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
        end if
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1
    
    ! Set up pointers
    if (present(z)) then
        local_z => z
    else
        local_z => l_z
    end if
    
    if (present(isuppz)) then
        local_isuppz => isuppz
    else
        local_isuppz => l_isuppz
    end if

    ! Query workspace size
    call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, &
                      local_m, w, local_z, ldz, local_isuppz, s_work, lwork, s_rwork, lrwork, &
                      s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    
    lwork  = max(1, int(real(s_work(1), wp)))
    lrwork = max(1, int(s_rwork(1)))
    liwork = max(1, int(s_iwork(1)))

    allocate(iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        if (allocation_status == 0) then
            allocate(work(lwork), stat=allocation_status)
            if (allocation_status == 0) then
                ! Call the actual routine
                call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, local_z, ldz, local_isuppz, work, lwork, rwork, lrwork, &
                              iwork, liwork, local_info)

                ! Copy results if needed
                if (present(m)) m = local_m
            else
                local_info = -1000
            end if
        else
            local_info = -1000
        end if
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevr:f77_heevr]].
!> See also: [[mfi_heevr]], [[f77_heevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix using RRR.
!>
!> `a` is overwritten. `z` must not alias `a` (LAPACK destroys `a` before
!> writing `z`). The alias check is best-effort: it compares the first
!> element's address, so overlapping sections or strided views may go
!> undetected.
pure subroutine mfi_zheevr(a, w, jobz, uplo, range, vl, vu, il, iu, abstol, m, z, isuppz, info)
    use iso_c_binding, only: c_loc, c_intptr_t
    integer, parameter :: wp = REAL64
    integer(c_intptr_t) :: pa, pz
    complex(REAL64), intent(inout), target :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64),      intent(out), optional, target :: z(:,:)
    integer,           intent(out), optional, target :: isuppz(:)
    integer,           intent(out), optional :: m
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: range
    character :: local_range
    real(REAL64), intent(in), optional :: vl
    real(REAL64) :: local_vl
    real(REAL64), intent(in), optional :: vu
    real(REAL64) :: local_vu
    real(REAL64), intent(in), optional :: abstol
    real(REAL64) :: local_abstol
    integer, intent(in), optional :: il
    integer :: local_il
    integer, intent(in), optional :: iu
    integer :: local_iu
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64),      pointer :: work(:), local_z(:,:)
    real(REAL64),      pointer :: rwork(:)
    integer,           pointer :: iwork(:), local_isuppz(:)
    complex(REAL64)      :: s_work(1)
    real(REAL64) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, lrwork, liwork, allocation_status, deallocation_status
    integer :: local_m
    complex(REAL64), target :: l_z(1,1)
    integer, target :: l_isuppz(2*size(a,1))  ! Default size for isuppz when not present
    work => null()
    rwork => null()
    iwork => null()
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(range)) then
        local_range = range
    else
        local_range = 'A'
    end if
    if (present(vl)) then
        local_vl = vl
    else
        local_vl = 0.0_wp
    end if
    if (present(vu)) then
        local_vu = vu
    else
        local_vu = 0.0_wp
    end if
    if (present(il)) then
        local_il = il
    else
        local_il = 1
    end if
    if (present(iu)) then
        local_iu = iu
    else
        local_iu = size(a,1)
    end if
    if (present(abstol)) then
        local_abstol = abstol
    else
        local_abstol = 0.0_wp
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    ! Best-effort aliasing guard (compares the first element only):
    ! LAPACK destroys A before writing Z, so a==z silently corrupts the
    ! selected eigenvectors.
    if (present(z)) then
        if (n > 0 .and. size(a,1) > 0 .and. size(a,2) > 0 .and. &
            size(z,1) > 0 .and. size(z,2) > 0) then
            pa = transfer(c_loc(a(1,1)), pa)
            pz = transfer(c_loc(z(1,1)), pz)
            if (pa == pz) then
                error stop "mfi_zheevr: 'z' must not alias 'a' (LAPACK destroys A before writing Z). Allocate a separate array for&
                    & z."
            end if
        end if
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1
    
    ! Set up pointers
    if (present(z)) then
        local_z => z
    else
        local_z => l_z
    end if
    
    if (present(isuppz)) then
        local_isuppz => isuppz
    else
        local_isuppz => l_isuppz
    end if

    ! Query workspace size
    call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, &
                      local_m, w, local_z, ldz, local_isuppz, s_work, lwork, s_rwork, lrwork, &
                      s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    
    lwork  = max(1, int(real(s_work(1), wp)))
    lrwork = max(1, int(s_rwork(1)))
    liwork = max(1, int(s_iwork(1)))

    allocate(iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        if (allocation_status == 0) then
            allocate(work(lwork), stat=allocation_status)
            if (allocation_status == 0) then
                ! Call the actual routine
                call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, local_z, ldz, local_isuppz, work, lwork, rwork, lrwork, &
                              iwork, liwork, local_info)

                ! Copy results if needed
                if (present(m)) m = local_m
            else
                local_info = -1000
            end if
        else
            local_info = -1000
        end if
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevr', local_info)
    end if
end subroutine
end module

