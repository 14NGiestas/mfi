module mfi_lapack_gghrd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGHRD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gghrd:sgghrd]], [[f77_gghrd:dgghrd]], [[f77_gghrd:cgghrd]], [[f77_gghrd:zgghrd]].
interface mfi_gghrd
    module procedure :: mfi_sgghrd
    module procedure :: mfi_dgghrd
    module procedure :: mfi_cgghrd
    module procedure :: mfi_zgghrd
end interface

contains

!> Modern interface for [[f77_gghrd:f77_gghrd]].
!> See also: [[mfi_gghrd]], [[f77_gghrd]].
!> Reduces a pair of matrices \( (A,B) \) to generalized upper Hessenberg form
!> by orthogonal/unitary transformations.
!>
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix
!> (normally from [[mfi_ggbal]]). When `q`/`z` are present they receive the
!> left/right transformation matrices (`compq`/`compz` default to `'I'`);
!> pass `compq='V'` or `compz='V'` to apply to an existing matrix. If `q`/`z`
!> are omitted, the corresponding transformations are not accumulated
!> (`'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid range, inconsistent sizes, or missing `q`/`z` for the requested
!> `compq`/`compz`).
pure subroutine mfi_sgghrd(a, b, ilo, ihi, q, compq, z, compz, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    character, intent(in), optional :: compz
    character :: local_compz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz
    real(REAL32), pointer :: local_q(:,:), local_z(:,:)
    real(REAL32), target :: s_q(1,1), s_z(1,1)
    local_q => s_q
    local_z => s_z
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'I'
    else
        local_compq = 'N'
    end if
    if (present(compz)) then
        local_compz = compz
    else if (present(z)) then
        local_compz = 'I'
    else
        local_compz = 'N'
    end if

    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    if (local_compq == 'N' .or. local_compq == 'n') then
        ldq = 1
        local_q => s_q
    else
        if (.not. present(q)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldq = max(1,size(q,1))
        local_q => q
    end if

    if (local_compz == 'N' .or. local_compz == 'n') then
        ldz = 1
        local_z => s_z
    else
        if (.not. present(z)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        local_z => z
    end if

    if (n == 0) then
        local_info = 0
        goto 404
    end if

    call f77_gghrd(local_compq, local_compz, n, local_ilo, local_ihi, &
                      a, lda, b, ldb, local_q, ldq, local_z, ldz, local_info)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gghrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gghrd:f77_gghrd]].
!> See also: [[mfi_gghrd]], [[f77_gghrd]].
!> Reduces a pair of matrices \( (A,B) \) to generalized upper Hessenberg form
!> by orthogonal/unitary transformations.
!>
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix
!> (normally from [[mfi_ggbal]]). When `q`/`z` are present they receive the
!> left/right transformation matrices (`compq`/`compz` default to `'I'`);
!> pass `compq='V'` or `compz='V'` to apply to an existing matrix. If `q`/`z`
!> are omitted, the corresponding transformations are not accumulated
!> (`'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid range, inconsistent sizes, or missing `q`/`z` for the requested
!> `compq`/`compz`).
pure subroutine mfi_dgghrd(a, b, ilo, ihi, q, compq, z, compz, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    real(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    character, intent(in), optional :: compz
    character :: local_compz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz
    real(REAL64), pointer :: local_q(:,:), local_z(:,:)
    real(REAL64), target :: s_q(1,1), s_z(1,1)
    local_q => s_q
    local_z => s_z
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'I'
    else
        local_compq = 'N'
    end if
    if (present(compz)) then
        local_compz = compz
    else if (present(z)) then
        local_compz = 'I'
    else
        local_compz = 'N'
    end if

    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    if (local_compq == 'N' .or. local_compq == 'n') then
        ldq = 1
        local_q => s_q
    else
        if (.not. present(q)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldq = max(1,size(q,1))
        local_q => q
    end if

    if (local_compz == 'N' .or. local_compz == 'n') then
        ldz = 1
        local_z => s_z
    else
        if (.not. present(z)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        local_z => z
    end if

    if (n == 0) then
        local_info = 0
        goto 404
    end if

    call f77_gghrd(local_compq, local_compz, n, local_ilo, local_ihi, &
                      a, lda, b, ldb, local_q, ldq, local_z, ldz, local_info)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gghrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gghrd:f77_gghrd]].
!> See also: [[mfi_gghrd]], [[f77_gghrd]].
!> Reduces a pair of matrices \( (A,B) \) to generalized upper Hessenberg form
!> by orthogonal/unitary transformations.
!>
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix
!> (normally from [[mfi_ggbal]]). When `q`/`z` are present they receive the
!> left/right transformation matrices (`compq`/`compz` default to `'I'`);
!> pass `compq='V'` or `compz='V'` to apply to an existing matrix. If `q`/`z`
!> are omitted, the corresponding transformations are not accumulated
!> (`'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid range, inconsistent sizes, or missing `q`/`z` for the requested
!> `compq`/`compz`).
pure subroutine mfi_cgghrd(a, b, ilo, ihi, q, compq, z, compz, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL32), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    character, intent(in), optional :: compz
    character :: local_compz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz
    complex(REAL32), pointer :: local_q(:,:), local_z(:,:)
    complex(REAL32), target :: s_q(1,1), s_z(1,1)
    local_q => s_q
    local_z => s_z
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'I'
    else
        local_compq = 'N'
    end if
    if (present(compz)) then
        local_compz = compz
    else if (present(z)) then
        local_compz = 'I'
    else
        local_compz = 'N'
    end if

    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    if (local_compq == 'N' .or. local_compq == 'n') then
        ldq = 1
        local_q => s_q
    else
        if (.not. present(q)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldq = max(1,size(q,1))
        local_q => q
    end if

    if (local_compz == 'N' .or. local_compz == 'n') then
        ldz = 1
        local_z => s_z
    else
        if (.not. present(z)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        local_z => z
    end if

    if (n == 0) then
        local_info = 0
        goto 404
    end if

    call f77_gghrd(local_compq, local_compz, n, local_ilo, local_ihi, &
                      a, lda, b, ldb, local_q, ldq, local_z, ldz, local_info)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gghrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gghrd:f77_gghrd]].
!> See also: [[mfi_gghrd]], [[f77_gghrd]].
!> Reduces a pair of matrices \( (A,B) \) to generalized upper Hessenberg form
!> by orthogonal/unitary transformations.
!>
!> `ilo`/`ihi` (optional, default `1`/`n`) delimit the active submatrix
!> (normally from [[mfi_ggbal]]). When `q`/`z` are present they receive the
!> left/right transformation matrices (`compq`/`compz` default to `'I'`);
!> pass `compq='V'` or `compz='V'` to apply to an existing matrix. If `q`/`z`
!> are omitted, the corresponding transformations are not accumulated
!> (`'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid range, inconsistent sizes, or missing `q`/`z` for the requested
!> `compq`/`compz`).
pure subroutine mfi_zgghrd(a, b, ilo, ihi, q, compq, z, compz, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(in), optional :: ilo
    integer :: local_ilo
    integer, intent(in), optional :: ihi
    integer :: local_ihi
    complex(REAL64), intent(inout), optional, target :: q(:,:), z(:,:)
    character, intent(in), optional :: compq
    character :: local_compq
    character, intent(in), optional :: compz
    character :: local_compz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, ldb, ldq, ldz
    complex(REAL64), pointer :: local_q(:,:), local_z(:,:)
    complex(REAL64), target :: s_q(1,1), s_z(1,1)
    local_q => s_q
    local_z => s_z
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (present(ilo)) then
        local_ilo = ilo
    else
        local_ilo = 1
    end if
    if (present(ihi)) then
        local_ihi = ihi
    else
        local_ihi = n
    end if
    if (present(compq)) then
        local_compq = compq
    else if (present(q)) then
        local_compq = 'I'
    else
        local_compq = 'N'
    end if
    if (present(compz)) then
        local_compz = compz
    else if (present(z)) then
        local_compz = 'I'
    else
        local_compz = 'N'
    end if

    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) /= n) then
        local_info = -1001
        goto 404
    end if
    if (local_ilo < 1 .or. local_ilo > max(1,n) .or. &
        local_ihi < min(local_ilo,n) .or. local_ihi > n) then
        local_info = -1001
        goto 404
    end if

    if (local_compq == 'N' .or. local_compq == 'n') then
        ldq = 1
        local_q => s_q
    else
        if (.not. present(q)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(q,1) < n .or. size(q,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldq = max(1,size(q,1))
        local_q => q
    end if

    if (local_compz == 'N' .or. local_compz == 'n') then
        ldz = 1
        local_z => s_z
    else
        if (.not. present(z)) then
            local_info = -1001
            goto 404
        end if
        if (n > 0 .and. (size(z,1) < n .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        local_z => z
    end if

    if (n == 0) then
        local_info = 0
        goto 404
    end if

    call f77_gghrd(local_compq, local_compz, n, local_ilo, local_ihi, &
                      a, lda, b, ldb, local_q, ldq, local_z, ldz, local_info)

 404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gghrd', local_info)
    end if
end subroutine
end module

