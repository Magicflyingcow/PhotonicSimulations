// Common controls for the two standalone hardware views.
if (self === top) document.body.classList.add('standalone');

const groups = document.querySelectorAll('.switcher button');
for (const button of groups) {
  button.addEventListener('click', () => {
    for (const item of groups) {
      item.setAttribute('aria-pressed', item === button);
      document.getElementById(item.getAttribute('aria-controls')).hidden = item !== button;
    }
  });
}

function animateChart(element) {
  if (matchMedia('(prefers-reduced-motion: reduce)').matches) return;
  element.animate([{clipPath:'inset(0 100% 0 0)'}, {clipPath:'inset(0)'}],
    {duration: 650, easing: 'cubic-bezier(.22,.61,.36,1)'});
}
