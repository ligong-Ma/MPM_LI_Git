// void Particle::compute_gimp_shape_deriv(Node *Nodelist,Mesh *mesh) {
//         double disx[27] = {}, disy[27] = {}, disz[27] = {};
//         int a1 = mesh->meshnode[0];
//         int a2 = mesh->meshnode[6];
//         double x1 = Nodelist[a1].coordinnate[0], y1 = Nodelist[a1].coordinnate[1], z1 = Nodelist[a1].coordinnate[2];
//         double x3 = Nodelist[a2].coordinnate[0], y3 = Nodelist[a2].coordinnate[1], z3 = Nodelist[a2].coordinnate[2];
//         double disx0 = (Xp[0] - x1) /Config::mesh_size;
//         double disy0 = (Xp[1] - y1) /Config::mesh_size;
//         double disz0 = (Xp[2] - z1) /Config::mesh_size;
//         int index[27] = {};
//
//         if (disz0 < 0.25 && abs(z1 - Config::bs_conditions[4][0]) > Constants::error) {
//             if (disy0 < 0.25 && abs(y1 - Config::bs_conditions[2][0]) > Constants::error) {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) {
//                     index[0] = a1 - Config::node_num_y - Config::node_num_xy - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_xy - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else //x????
//                 {
//                     index[0] = a1 - Config::node_num_xy - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 }
//             } else if (disy0 > 0.75 && abs(y3 - Config::bs_conditions[3][0]) > Constants::error) //y?????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y - Config::node_num_xy;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_xy;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else //x????
//                 {
//                     index[0] = a1 - Config::node_num_xy;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 }
//             } else //y????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y - Config::node_num_xy;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_xy;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 } else {
//                     index[0] = a1 - Config::node_num_xy;
//                     index[1] = index[0] + 1; //x????
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     for (int k = 0; k < 4; k++)
//                         index[4 + k] = index[k] + Config::node_num_xy, index[8 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 12;
//                 }
//             }
//         }
//         //z????
//         else if (disz0 > 0.75 && abs(z3 - Config::bs_conditions[5][0]) > Constants::error) {
//             if (disy0 < 0.25 && abs(y1 - Config::bs_conditions[2][0]) > Constants::error) //y????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - 1 - Config::node_num_y;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else //x????
//                 {
//                     index[0] = a1 - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 }
//             } else if (disy0 > 0.75 && abs(y3 - Config::bs_conditions[3][0]) > Constants::error) //y?????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy, index[18 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 27;
//                 } else //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 }
//             } else //y????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy, index[12 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 18;
//                 } else {
//                     index[0] = a1;
//                     index[1] = index[0] + 1; //x????
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     for (int k = 0; k < 4; k++)
//                         index[4 + k] = index[k] + Config::node_num_xy, index[8 + k] = index[k] + 2 * Config::node_num_xy;
//                     support_num = 12;
//                 }
//             }
//         }
//         else {
//             if (disy0 < 0.25 && abs(y1 - Config::bs_conditions[2][0]) > Constants::error) //y????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy;
//                     support_num = 18;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy;
//                     support_num = 18;
//                 } else //x????
//                 {
//                     index[0] = a1 - 1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy;
//                     support_num = 12;
//                 }
//             } else if (disy0 > 0.75 && abs(y3 - Config::bs_conditions[3][0]) > Constants::error) //y?????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy;
//                     support_num = 18;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     index[6] = index[3] + Config::node_num_y;
//                     index[7] = index[6] + 1;
//                     index[8] = index[6] + 2;
//                     for (int k = 0; k < 9; k++)
//                         index[9 + k] = index[k] + Config::node_num_xy;
//                     support_num = 18;
//                 } else //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + 2;
//                     index[3] = index[0] + Config::node_num_y;
//                     index[4] = index[3] + 1;
//                     index[5] = index[3] + 2;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy;
//                     support_num = 12;
//                 }
//             } else //y????
//             {
//                 if (disx0 < 0.25 && abs(x1 - Config::bs_conditions[0][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1 - Config::node_num_y;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy;
//                     support_num = 12;
//                 } else if (disx0 > 0.75 && abs(x3 - Config::bs_conditions[1][0]) > Constants::error) //x????
//                 {
//                     index[0] = a1;
//                     index[1] = index[0] + 1;
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     index[4] = index[2] + Config::node_num_y;
//                     index[5] = index[4] + 1;
//                     for (int k = 0; k < 6; k++)
//                         index[6 + k] = index[k] + Config::node_num_xy;
//                     support_num = 12;
//                 } else {
//                     index[0] = a1;
//                     index[1] = index[0] + 1; //x????
//                     index[2] = index[0] + Config::node_num_y;
//                     index[3] = index[2] + 1;
//                     for (int k = 0; k < 4; k++)
//                         index[4 + k] = index[k] + Config::node_num_xy;
//                     support_num = 8;
//                 }
//             }
//         }
//         for (int k = 0; k < support_num; ++k) {
//             int num = index[k];
//             disx[k] = (Xp[0] - Nodelist[num].coordinnate[0]) /Config::mesh_size;
//             disy[k] = (Xp[1] - Nodelist[num].coordinnate[1]) /Config::mesh_size;
//             disz[k] = (Xp[2] - Nodelist[num].coordinnate[2]) /Config::mesh_size;
//         }
//         double sx = 0, sy = 0, sz = 0;
//         double dx = 0, dy = 0, dz = 0;
//
//         for (int n = 0; n < support_num; ++n) {
//             support_node_indices[n] = index[n];
//             if (abs(disx[n]) <= 0.25)
//                 sx = (7 - 16 * abs(disx[n]) * abs(disx[n])) * 0.125, dx = -4 * disx[n];
//             else if (abs(disx[n]) <= 0.75)
//                 sx = 1 - abs(disx[n]), dx = -1 * disx[n] / abs(disx[n]);
//             else if (abs(disx[n]) <= 1.25)
//                 sx = (5 - 4 * abs(disx[n])) * 0.25 * (5 - 4 * abs(disx[n])) * 0.25, dx =
//                         2 * disx[n] - 2.5 * disx[n] / abs(disx[n]);
//             else
//                 sx = dx = 0;
//
//             if (abs(disy[n]) <= 0.25)
//                 sy = (7 - 16 * abs(disy[n]) * abs(disy[n])) * 0.125, dy = -4 * disy[n];
//             else if (abs(disy[n]) <= 0.75)
//                 sy = 1 - abs(disy[n]), dy = -1 * disy[n] / abs(disy[n]);
//             else if (abs(disy[n]) <= 1.25)
//                 sy = (5 - 4 * abs(disy[n])) * 0.25 * (5 - 4 * abs(disy[n])) * 0.25, dy =
//                         2 * disy[n] - 2.5 * disy[n] / abs(disy[n]);
//             else
//                 sy = dy = 0;
//
//             if (abs(disz[n]) <= 0.25)
//                 sz = (7 - 16 * abs(disz[n]) * abs(disz[n])) * 0.125, dz = -4 * disz[n];
//             else if (abs(disz[n]) <= 0.75)
//                 sz = 1 - abs(disz[n]), dz = -1 * disz[n] / abs(disz[n]);
//             else if (abs(disz[n]) <= 1.25)
//                 sz = (5 - 4 * abs(disz[n])) * 0.25 * (5 - 4 * abs(disz[n])) * 0.25, dz =
//                         2 * disz[n] - 2.5 * disz[n] / abs(disz[n]);
//             else
//                 sz = dz = 0;
//             phi[n] = sx * sy * sz;
//             delta_phi[0][n] = dx * sy * sz /Config::mesh_size;
//             delta_phi[1][n] = sx * dy * sz /Config::mesh_size;
//             delta_phi[2][n] = sx * sy * dz /Config::mesh_size;
//         }
//     }
// inline void node_contact() {
// #pragma omp parallel for schedule(static)
//     for (int i = 0; i < Config::node_num; ++i) {
//         const Node *node = &Nodelist[i];
//         for (int cont = 0; cont < Contact::contact_num; ++cont) {
//             const int body1 = Contact::contact_body[cont][0] - 1;
//             const int body2 = Contact::contact_body[cont][1] - 1;
//             const double m1 = node->mass[body1];
//             const double m2 = node->mass[body2];
//             if (m1 <= Config::truncation_quality || m2 <= Config::truncation_quality)
//                 continue;
//             const bool conttype = Contact::contact_pair[cont];
//             double contantu = Contact::contact_factor[cont];
//             if (!conttype)
//                 continue;
//             double mndir1[3] = {node->Nodalmndir[body1][0], node->Nodalmndir[body1][1], node->Nodalmndir[body1][2]};
//             double mndir2[3] = {node->Nodalmndir[body2][0], node->Nodalmndir[body2][1], node->Nodalmndir[body2][2]};
//             const double temp1 = sqrt(mndir1[0] * mndir1[0] + mndir1[1] * mndir1[1] + mndir1[2] * mndir1[2]);
//             const double temp2 = sqrt(mndir2[0] * mndir2[0] + mndir2[1] * mndir2[1] + mndir2[2] * mndir2[2]);
//             for (int j = 0; j < 3; j++) {
//                 mndir1[j] /= temp1;
//                 mndir2[j] /= temp2;
//             }
//             double mvx1 = node->mv[body1][0];
//             double mvx2 = node->mv[body2][0];
//             double mvy1 = node->mv[body1][1];
//             double mvy2 = node->mv[body2][1];
//             double mvz1 = node->mv[body1][2];
//             double mvz2 = node->mv[body2][2];
//
//             double nx = mndir1[0] - mndir2[0];
//             double ny = mndir1[1] - mndir2[1];
//             double nz = mndir1[2] - mndir2[2];
//
//             double tt = sqrt(nx * nx + ny * ny + nz * nz);
//             if (tt > 0) {
//                 nx = nx / tt;
//                 ny = ny / tt;
//                 nz = nz / tt;
//             }
//             const double crit = (mvx1 * m2 - mvx2 * m1) * nx + (mvy1 * m2 - mvy2 * m1) * ny + (mvz1 * m2 - mvz2 * m1)
//                           * nz;
//             if (crit <= 0)
//                 continue;
//
//             if (const double threshold = 0.4 * Config::mesh_size; !judge_distance(
//                 node->relatedMps[body1], node->relatedMps[body2], threshold))
//                 continue;
//             double cforce[Constants::Dimension];
//             double fstick[Constants::Dimension];
//             double mt = (m1 + m2) * Config::dt;
//             double nomforce = abs(crit / mt);
//             if (contantu > 0) {
//                 cforce[0] = (mvx1 * m2 - mvx2 * m1) / mt;
//                 cforce[1] = (mvy1 * m2 - mvy2 * m1) / mt;
//                 cforce[2] = (mvz1 * m2 - mvz2 * m1) / mt;
//                 fstick[0] = cforce[0] - nomforce * nx;
//                 fstick[1] = cforce[1] - nomforce * ny;
//                 fstick[2] = cforce[2] - nomforce * nz;
//                 double tanforce = sqrt(
//                     fstick[0] * fstick[0] + fstick[1] * fstick[1] + fstick[2] * fstick[2]);
//                 double val_fslip = nomforce * contantu;
//                 if (val_fslip < tanforce) {
//                     cforce[0] = nomforce * nx + val_fslip * (fstick[0] / tanforce);
//                     cforce[1] = nomforce * ny + val_fslip * (fstick[1] / tanforce);
//                     cforce[2] = nomforce * nz + val_fslip * (fstick[2] / tanforce);
//                 }
//             } else {
//                 cforce[0] = nomforce * nx;
//                 cforce[1] = nomforce * ny;
//                 cforce[2] = nomforce * nz;
//             }
//             if (!node->constrain[0]) {
//                 node->mv[body1][0] -= cforce[0] * Config::dt;
//                 node->force[body1][0] -= cforce[0];
//                 node->accel[body1][0] = node->force[body1][0] / m1;
//                 node->mv[body2][0] += cforce[0] * Config::dt;
//                 node->force[body2][0] += cforce[0];
//                 node->accel[body2][0] = node->force[body2][0] / m2;
//             }
//             if (!node->constrain[1]) {
//                 node->mv[body1][1] -= cforce[1] * Config::dt;
//                 node->force[body1][1] -= cforce[1];
//                 node->accel[body1][1] = node->force[body1][1] / m1;
//                 node->mv[body2][1] += cforce[1] * Config::dt;
//                 node->force[body2][1] += cforce[1];
//                 node->accel[body2][1] = node->force[body2][1] / m2;
//             }
//             if (!node->constrain[2]) {
//                 node->mv[body1][2] -= cforce[2] * Config::dt;
//                 node->force[body1][2] -= cforce[2];
//                 node->accel[body1][2] = node->force[body1][2] / m1;
//                 node->mv[body2][2] += cforce[2] * Config::dt;
//                 node->force[body2][2] += cforce[2];
//                 node->accel[body2][2] = node->force[body2][2] / m2;
//             }
//         }
//     }
// }

// void Particle::map_to_node(const int n, const Node *node) const {
//     const double node_mass = phi[n] * mass;
//     const double delta_phi_x = delta_phi[0][n];
//     const double delta_phi_y = delta_phi[1][n];
//     const double delta_phi_z = delta_phi[2][n];
//     double outward_normal_x = 0.0;
//     double outward_normal_y = 0.0;
//     double outward_normal_z = 0.0;
//     if (Config::contact_bool) {
//         const double dx = node->coordinnate[0] - Xp[0];
//         const double dy = node->coordinnate[1] - Xp[1];
//         const double dz = node->coordinnate[2] - Xp[2];
//         const double dis2 = dx * dx + dy * dy + dz * dz;
//         outward_normal_x = delta_phi_x * mass;
//         outward_normal_y = delta_phi_y * mass;
//         outward_normal_z = delta_phi_z * mass;
//         omp_set_lock(&node->omp_locks[Bodynum-1]);
//         if (const double old_min_dis = node->min_dis[Bodynum-1]; dis2 < old_min_dis * old_min_dis) {
//             node->min_dis[Bodynum-1] = std::sqrt(dis2);
//             node->minMP[Bodynum-1] = MPnum - 1;
//         }
//         node->relatedMps[Bodynum-1].emplace_back(MPnum - 1);
//         omp_unset_lock(&node->omp_locks[Bodynum-1]);
//     }
//     if (node_mass <= Config::truncation_quality) {
//         return;
//     }
//     const double mvx = MPv[0] * node_mass;
//     const double mvy = MPv[1] * node_mass;
//     const double mvz = MPv[2] * node_mass;
//
//     const double vol = volt;
//
//     const double dphidx = delta_phi_x * vol;
//     const double dphidy = delta_phi_y * vol;
//     const double dphidz = delta_phi_z * vol;
//
//     const double sx = MPstress[0] - bqfstress;
//     const double sy = MPstress[1] - bqfstress;
//     const double sz = MPstress[2] - bqfstress;
//     const double sxy = MPstress[3];
//     const double syz = MPstress[4];
//     const double sxz = MPstress[5];
//
//     const double fintextx =
//             -(sx * dphidx + sxy * dphidy + sxz * dphidz) + phi[n] * MPf[0];
//
//     const double fintexty =
//             -(sy * dphidy + sxy * dphidx + syz * dphidz) + phi[n] * MPf[1];
//
//     const double fintextz =
//             -(sz * dphidz + sxz * dphidx + syz * dphidy) + phi[n] * MPf[2];
//
// #pragma omp atomic
//     node->mass[Bodynum-1] += node_mass;
//
// #pragma omp atomic
//     node->mv[Bodynum-1][0] += mvx;
//
// #pragma omp atomic
//     node->mv[Bodynum-1][1] += mvy;
//
// #pragma omp atomic
//     node->mv[Bodynum-1][2] += mvz;
//
//     if (std::abs(fintextx) > Config::unbalanced_force || std::abs(fintexty) > Config::unbalanced_force ||
//         std::abs(fintextz) >
//         Config::unbalanced_force) {
// #pragma omp atomic
//         node->force[Bodynum-1][0] += fintextx;
// #pragma omp atomic
//         node->force[Bodynum-1][1] += fintexty;
// #pragma omp atomic
//         node->force[Bodynum-1][2] += fintextz;
//     }
//     if (Config::contact_bool) {
// #pragma omp atomic
//         node->Nodalmndir[Bodynum-1][0] += outward_normal_x;
//
// #pragma omp atomic
//         node->Nodalmndir[Bodynum-1][1] += outward_normal_y;
//
// #pragma omp atomic
//         node->Nodalmndir[Bodynum-1][2] += outward_normal_z;
//     }
// }