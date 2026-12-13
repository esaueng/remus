// A shaded illustration of the default part. The adjacent engineering sheet
// uses the kernel's projections. Both views share one set of dimensions.
import { boltInset, fmt } from '../src/part.js';

export function illustration(p) {
  const scale = 5.75;
  const rx = p.width / 2, ry = p.depth / 2, r = p.corner;
  const inset = boltInset(p);
  const plate = p.thickness * scale * 0.8;
  const rise = p.bossHeight * scale * 0.8;
  const boss = p.boss * scale / 2;
  const bore = p.bore * scale / 2;
  // Rotate in the plate plane, then tilt toward the reader. A projected
  // circle has a vertical radius of 0.6 times its horizontal radius.
  const project = (x, y) => [scale * (0.8 * x + 0.6 * y), scale * (-0.36 * x + 0.48 * y)];
  const point = (x, y) => project(x, y).map(n => n.toFixed(2)).join(' ');
  const arc = (radius, end) => `A${radius} ${radius * 0.6} 0 0 0 ${end}`;
  const left = project(-rx + r, -ry + r);
  const right = project(rx - r, ry - r);
  const start = `${left[0] - scale * r} ${left[1]}`;
  const end = `${right[0] + scale * r} ${right[1]}`;
  const rim = `M${start} ${arc(scale*r,point(-rx,-ry+r))} L${point(-rx,ry-r)}
    ${arc(scale*r,point(-rx+r,ry))} L${point(rx-r,ry)} ${arc(scale*r,end)}`;
  const outline = `${rim} ${arc(scale*r,point(rx,ry-r))} L${point(rx,-ry+r)}
    ${arc(scale*r,point(rx-r,-ry))} L${point(-rx+r,-ry)} ${arc(scale*r,start)}Z`;
  const wall = (radius, drop) => `M${-radius} 0 v${drop} ${arc(radius, radius+' '+drop)} v${-drop}Z`;
  const ellipse = (radius, fill) => `<ellipse rx="${radius}" ry="${radius*0.6}" fill="url(#${fill})"/>`;
  const holes = [-1, 1].flatMap(i => [-1, 1].map(j =>
    `<g transform="translate(${point(i*(rx-inset),j*(ry-inset))})">${ellipse(p.bolt*scale/2,'drill')}</g>`
  )).join('');
  // Extension lines follow the two bottom edges out past the radii.
  const dimension = (a, b, offset, value) => {
    const [x, y] = project(...a);
    const [u, v] = project(...b);
    const length = Math.hypot(u-x, v-y);
    const tilt = Math.atan2(v-y, u-x) * 180 / Math.PI;
    return `<g transform="translate(${x} ${y+plate}) rotate(${tilt})">
      <path d="M0 5V${offset+7} M${length} 5V${offset+7} M0 ${offset}H${length}"/>
      <path d="M-5 ${offset+6}l10 -12 M${length-5} ${offset+6}l10 -12" stroke-width="2"/>
      <text x="${length/2}" y="${offset+6}" text-anchor="middle">${fmt(value)} mm</text></g>`;
  };
  const gradient = (id, colors) => `<linearGradient id="${id}">${colors.map(([at,color]) =>
    `<stop offset="${at}%" stop-color="#${color}"/>`).join('')}</linearGradient>`;

  return `<svg class="part-art" viewBox="0 0 700 500" role="img" aria-labelledby="art-title">
    <title id="art-title">Bearing block, ${fmt(p.width)} × ${fmt(p.depth)} mm, with a ${fmt(p.bore)} mm through bore and four mounting holes</title>
    <defs>
      ${gradient('machined', [[0,'8b959b'],[3,'adb9be'],[8,'c3cdd1'],[30,'abb7bd'],[33,'e3e8ea'],[36,'85939b'],[40,'63717b'],[94,'86949d'],[100,'56636d']])}
      ${gradient('turned', [[0,'7d8b94'],[10,'b8c4cb'],[26,'e4eaec'],[43,'b9c3c8'],[69,'6b7983'],[86,'85949e'],[100,'64727c']])}
      ${gradient('drill', [[0,'65737d'],[24,'344049'],[75,'536069'],[100,'99a6aa']])}
      ${gradient('cut', [[0,'ff8a47'],[25,'f56221'],[70,'d63d09'],[100,'a72b06']])}
      <linearGradient id="face" x2="0.7" y2="1"><stop stop-color="#fff"/><stop offset="1" stop-color="#dce3e6"/></linearGradient>
      <pattern id="grain" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(-24.23)">
        <path d="M0 0H4" stroke="#354652" stroke-width=".5" opacity=".28"/>
      </pattern>
      <filter id="soft" x="-35%" y="-60%" width="180%" height="240%"><feGaussianBlur stdDeviation="10"/></filter>
    </defs>
    <g transform="translate(350 222)" fill="none" stroke="#26323b" stroke-width="1.7" stroke-linejoin="round">
      <path d="${outline}" transform="translate(5 ${plate+14})" fill="#1d2d36" stroke="none" opacity=".22" filter="url(#soft)"/>
      <path d="${rim} V${right[1]-plate} L${left[0]-scale*r} ${left[1]-plate}Z" transform="translate(0 ${plate})" fill="url(#machined)" stroke="none"/>
      <path d="${rim}" transform="translate(0 ${plate})"/>
      <path d="M${start}v${plate} M${end}v${plate}"/>
      <path d="${outline}" fill="url(#face)"/>
      <path d="${outline}" fill="url(#grain)" stroke="none"/>
      ${holes}
      <ellipse cx="14" cy="3" rx="${boss}" ry="${boss*.6}" filter="url(#soft)" opacity=".36" fill="#2a3642" stroke="none"/>
      <g transform="translate(0 ${-rise})">
        <path d="${wall(boss,rise)}" fill="url(#turned)"/>
        ${ellipse(boss,'face')}
        ${ellipse(bore,'cut')}
      </g>
      <g class="art-dims" stroke-width="1.1">
        ${dimension([-rx,-ry],[-rx,ry],45,p.depth)}
        ${dimension([-rx,ry],[rx,ry],45,p.width)}
        <path d="M0 -168V${-rise+20}" stroke-dasharray="15 5 2 5" stroke="#c34310"/>
        <path d="M${bore} ${-rise}l102 -104h100"/>
        <circle cx="${bore}" cy="${-rise}" r="4" fill="#d4461c" stroke="none"/>
        <text x="${bore+110}" y="${-rise-115}">Ø${fmt(p.bore)} THRU</text>
      </g>
    </g>
  </svg>`;
}
