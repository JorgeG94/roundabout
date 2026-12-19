! Kappa-shear column core, shared by the local column kernel and the migrated-record kernel
! (one source text => the same arithmetic on whichever rank solves the column).
! In: ws(lane, S_H_SD/U/V/T/S_SD, 1:nz, blk) surface-down, f2_val, merge_on, h_merge (merge
! threshold, m: H_VANISHED or ks_merge_threshold).
! Out: ws(lane, S_KAPPA_AVG_SD / S_TKE_AVG_SD, 1:nz+1, blk), n_out (cost proxy), cstat (run counters).
            do_merge = .false.
            if (merge_on) then
               !$acc loop seq
               do k = 1, nz
                  if (ws(lane, S_H_SD, k, blk) < h_merge) then
                     do_merge = .true.
                     exit
                  end if
               end do
            end if


            if (do_merge) then
               ! ---- Merge path: raw thickness.
               ! Build maps -> merge fields -> solve on nzc -> interp back.
               call massless_build_maps(KS_LD, KS_WL, ws(lane, S_H_SD, 1, blk), nz, h_merge, nzc, &
                                        ws(lane, S_HC, 1, blk), iws(lane, 1, blk), &
                                        ws(lane, S_KF, 1, blk))
               call massless_merge_fields(KS_LD, KS_WL, ws(lane, S_H_SD, 1, blk), &
                                          iws(lane, 1, blk), nz, nzc, &
                                          ws(lane, S_U_SD, 1, blk), &
                                          ws(lane, S_V_SD, 1, blk), &
                                          ws(lane, S_T_SD, 1, blk), &
                                          ws(lane, S_S_SD, 1, blk), &
                                          ws(lane, S_UC, 1, blk), &
                                          ws(lane, S_VC, 1, blk), &
                                          ws(lane, S_TC, 1, blk), &
                                          ws(lane, S_SC, 1, blk), &
                                          ws(lane, S_HC_ACC, 1, blk))
               call ks_solve_column(nzw, ws(lane, 1, 1, blk), nzc, dt, f2_val, this%rho0, &
                                    this%ri_crit, this%shearmix_rate, &
                                    this%fri_curvature, this%c_n, this%c_s, &
                                    this%lambda, this%kappa_0, this%kappa_seed, &
                                    this%kappa_trunc, this%tke_bg, this%tol_err, &
                                    this%max_inner_it, this%max_substep_it, &
                                    this%dt_refine_trials, this%active_window, &
                                    this%active_window_margin, &
                                    this%src_max_chg, this%vel_underflow, &
                                    this%restrictive_tol, this%eos, &
                                    ws(lane, S_HC, 1, blk), ws(lane, S_UC, 1, blk), &
                                    ws(lane, S_VC, 1, blk), ws(lane, S_TC, 1, blk), &
                                    ws(lane, S_SC, 1, blk), this%lz_rescale, &
                                    ws(lane, S_IDZ_S, 1, blk), &
                                    ws(lane, S_IDZ_INT_S, 1, blk), &
                                    ws(lane, S_HINT_S, 1, blk), &
                                    ws(lane, S_IL2_S, 1, blk), &
                                    ws(lane, S_KAPPA_C, 1, blk), &
                                    ws(lane, S_TKE_C, 1, blk), n_out, cstat)
               call massless_interp_back(KS_LD, KS_WL, ws(lane, S_KAPPA_C, 1, blk), &
                                         iws(lane, 1, blk), ws(lane, S_KF, 1, blk), nz, &
                                         ws(lane, S_KAPPA_AVG_SD, 1, blk))
               call massless_interp_back(KS_LD, KS_WL, ws(lane, S_TKE_C, 1, blk), &
                                         iws(lane, 1, blk), ws(lane, S_KF, 1, blk), nz, &
                                         ws(lane, S_TKE_AVG_SD, 1, blk))
            else
               ! ---- Floor path (knob off, or knob on + healthy column): gather floor at
               ! H_VANISHED (already applied by the gather when the knob is off), solve on nz.
               if (merge_on) then
                  !$acc loop seq
                  do k = 1, nz
                     ws(lane, S_H_SD, k, blk) = max(ws(lane, S_H_SD, k, blk), H_VANISHED)
                  end do
               end if

               ! ---- Adaptive outer solve (thickness grids, background pre-step and EOS
               !      buoyancy derivatives are done inside) ----
               call ks_solve_column(nzw, ws(lane, 1, 1, blk), nz, dt, f2_val, this%rho0, &
                                    this%ri_crit, this%shearmix_rate, &
                                    this%fri_curvature, this%c_n, this%c_s, &
                                    this%lambda, this%kappa_0, this%kappa_seed, &
                                    this%kappa_trunc, this%tke_bg, this%tol_err, &
                                    this%max_inner_it, this%max_substep_it, &
                                    this%dt_refine_trials, this%active_window, &
                                    this%active_window_margin, &
                                    this%src_max_chg, this%vel_underflow, &
                                    this%restrictive_tol, this%eos, &
                                    ws(lane, S_H_SD, 1, blk), ws(lane, S_U_SD, 1, blk), &
                                    ws(lane, S_V_SD, 1, blk), ws(lane, S_T_SD, 1, blk), &
                                    ws(lane, S_S_SD, 1, blk), this%lz_rescale, &
                                    ws(lane, S_IDZ_S, 1, blk), &
                                    ws(lane, S_IDZ_INT_S, 1, blk), &
                                    ws(lane, S_HINT_S, 1, blk), &
                                    ws(lane, S_IL2_S, 1, blk), &
                                    ws(lane, S_KAPPA_AVG_SD, 1, blk), &
                                    ws(lane, S_TKE_AVG_SD, 1, blk), n_out, cstat)
            end if
